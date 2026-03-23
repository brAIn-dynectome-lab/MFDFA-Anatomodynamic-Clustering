function flag = clustering_pipeline(config)
% CLUSTERING_PIPELINE
% Run full clustering pipeline:
%   1) cluster_percent_save → clustering + stability + cluster_details
%   2) classify_percent_save → patient-level cluster proportions
%   3) Save one CSV per feature
%
% flag = clustering_pipeline(config)
%
% Inputs
% ------
% config : struct (optional)
%   - feature_fields   : cellstr of feature names
%   - input_dir        : base directory containing ATL/TPA patient folders
%   - atlas_dir        : directory with atlas/VEP files
%   - vep_file         : VEP atlas filename (within atlas_dir)
%   - csv_output_dir   : directory to save CSVs
%
% Outputs
% -------
% flag : scalar flag (1 on successful completion)

if nargin < 1
    config = clustering_config();
end

fields = config.feature_fields;
fprintf('Running full clustering pipeline (%d features)\n', length(fields));

for field_no = 1:length(fields)
    field_name = fields{field_no};
    fprintf('\n--- Feature %d/%d: %s ---\n', field_no, length(fields), field_name);

    % Step 1: clustering + stability
    cluster_details = cluster_percent_save(config, field_name);

    % Step 2: patient-level proportions table
    dataset = classify_percent_save(cluster_details, config);

    % Step 3: save CSV for Python
    csv_file = fullfile(config.csv_output_dir, sprintf('%s_all.csv', field_name));
    writetable(dataset, csv_file);
    fprintf('Saved: %s\n', csv_file);
end

flag = 1;
fprintf('\nAll CSVs ready!\n');
end

%% CLUSTERING AND PREPROCESSING

function cluster_details = cluster_percent_save(config, field_name)
% CLUSTER_PERCENT_SAVE
% Aggregate all contacts, run PCA + k-means, and compute stability.

atl_folder = fullfile(config.input_dir, 'ATL');
tpa_folder = fullfile(config.input_dir, 'TPA');

vep_table = readtable(fullfile(config.atlas_dir, config.vep_file), ...
                      'Sheet', 'Groups');

atl_patients = dir(fullfile(atl_folder, '*_*'));
tpa_patients = dir(fullfile(tpa_folder, '*_*'));
all_patients = [atl_patients; tpa_patients];

n_patients = length(all_patients);
n_atl      = length(atl_patients);

fprintf('Found %d ATL + %d TPA = %d total patients\n', ...
        n_atl, length(tpa_patients), n_patients);

% Aggregate features per patient
pat_data     = struct();
feats_length = zeros(n_patients, 1);

for pat_no = 1:n_patients
    fprintf('  Patient %d/%d: %s\n', pat_no, n_patients, all_patients(pat_no).name);
    pat_data = aggregate_patient_seizures( ...
        pat_data, all_patients(pat_no), field_name, vep_table);
    feats_length(pat_no) = size(pat_data.(all_patients(pat_no).name).feats, 1);
end

% Compile all contacts into a single matrix
[compiled_data, hippocampus_labels, compiled_grps_labels, patient_id] = ...
    compile_all_contacts(pat_data, feats_length, all_patients);

% Z-score (per contact) + PCA + k-means
normalized_data = zscore(compiled_data, [], 2);
[~, score, ~, ~, explained] = pca(normalized_data, 'Rows', 'all');

idx = find(cumsum(explained) > 95, 1);
pca_data = score(:, 1:idx);

% Optimal K via Davies–Bouldin
eva = evalclusters( ...
    pca_data, ...
    @(X,K) kmeans(X, K, 'Replicates', 10, 'EmptyAction', 'singleton'), ...
    'DaviesBouldin', 'KList', 1:10);

K = eva.OptimalK;

[clust_idx, ~] = kmeans(pca_data, K, 'Replicates', 10, 'EmptyAction', 'singleton');

% Cluster stability (bootstrap + LOPO CV)
cv_results = compute_stability(normalized_data, clust_idx, patient_id, feats_length, K);

% Cluster details (label composition, means, etc.)
cluster_details = build_cluster_details( ...
    compiled_data, K, clust_idx, compiled_grps_labels, ...
    hippocampus_labels, patient_id, pat_data, cv_results);
end

function pat_data = aggregate_patient_seizures( ...
    pat_data, patient_dir, field_name, vep_table)
% AGGREGATE_PATIENT_SEIZURES
% Aggregate all seizure-level VEP features for a single patient.

    patient_name = patient_dir.name;
    patient_path = fullfile(patient_dir.folder, patient_name, '*_bipolar_2');
    seizure_dirs = dir(patient_path);
    sz_ct        = length(seizure_dirs);

    if sz_ct == 0
        warning('No seizures found: %s', patient_path);
        return;
    end

    fprintf('    %d seizures\n', sz_ct);

    % Load FIRST seizure to get base table size (number of labels)
    first_seizure_file = fullfile( ...
        seizure_dirs(1).folder, seizure_dirs(1).name, ...
        sprintf('Results/%s/all.mat', field_name));

    if ~exist(first_seizure_file, 'file')
        warning('Missing: %s', first_seizure_file);
        return;
    end

    feat_data  = load(first_seizure_file);
    feat_table = table2array(feat_data.vep_feats.t);
    og_data_size = size(feat_table, 1);

    og_data     = NaN(og_data_size * sz_ct, 10);
    og_data_sno = 1:(og_data_size * sz_ct);
    feat_labels = cell(1, sz_ct);

    % Load each seizure's table and stack vertically
    for table_no = 1:sz_ct
        feat_file = fullfile( ...
            seizure_dirs(table_no).folder, seizure_dirs(table_no).name, ...
            sprintf('Results/%s/all.mat', field_name));

        feat_data  = load(feat_file);
        feat_table = table2array(feat_data.vep_feats.t);
        feat_labels{table_no} = string(feat_data.vep_feats.t.Properties.RowNames);

        start_idx = (table_no - 1) * og_data_size + 1;
        end_idx   = table_no * og_data_size;

        og_data(og_data_sno(start_idx:end_idx), :) = feat_table;
    end

    % Build contact-level labels
    label_idx = 1;

    for sz_no = 1:sz_ct
        for label_no = 1:og_data_size
            % Surgical resection type: ATL/AH vs TPA
            if contains(patient_dir.folder, 'ATL')
                resected_label(label_idx) = "Hippocampus-Resected";
            else
                resected_label(label_idx) = "Hippocampus-Spared";
            end

            feat_label(label_idx) = feat_labels{sz_no}(label_no);

            grp_idx = find(contains(vep_table.IpConLabel, feat_label(label_idx)));
            if ~isempty(grp_idx)
                grp_label(label_idx) = string(vep_table.IpConGroup(grp_idx));
            end

            label_idx = label_idx + 1;
        end
    end

    % Filter NaNs
    [row2, ~]      = find(~isnan(og_data(:, 1)));
    reduced_data   = og_data(row2, :);
    reduced_hipp_labels = resected_label(row2);
    reduced_grp_labels  = grp_label(row2);

    % Remove entries without group labels
    row3 = find(~ismissing(reduced_grp_labels));

    pat_data.(patient_name).feats         = reduced_data(row3, :);
    pat_data.(patient_name).groups        = reduced_grp_labels(row3);
    pat_data.(patient_name).resectiontype = reduced_hipp_labels(row3);

    fprintf('    → %d valid contacts\n', length(row3));
end

function [compiled_data, hippocampus_labels, compiled_grps_labels, pat_idx] = ...
    compile_all_contacts(pat_data, feats_length, all_patients)
% COMPILE_ALL_CONTACTS
% Compile all patient contacts into one matrix and associated label vectors.

    tot_mkdirentries = length(feats_length);
    total_contacts   = sum(feats_length);

    compiled_data       = zeros(total_contacts, 10);
    hippocampus_labels  = strings(1, total_contacts);
    compiled_grps_labels = strings(1, total_contacts);

    pat_idx   = 1;
    end_limit = 0;

    for pat_no = 1:tot_mkdirentries
        patient_name = all_patients(pat_no).name;

        load_pat_data   = pat_data.(patient_name).feats;
        load_hipp_labels = pat_data.(patient_name).resectiontype;
        load_grp_labels  = pat_data.(patient_name).groups;

        end_limit = feats_length(pat_no) + end_limit;

        compiled_data(pat_idx:end_limit, :)     = load_pat_data;
        hippocampus_labels(pat_idx:end_limit)   = load_hipp_labels;
        compiled_grps_labels(pat_idx:end_limit) = load_grp_labels;

        pat_idx = feats_length(pat_no) + pat_idx;
    end

    fprintf('Compiled %d contacts from %d patients\n', ...
            total_contacts, tot_mkdirentries);
end

%% STABILITY ANALYSIS

function cv_results = compute_stability(normalized_data, clust_idx, patient_id, feats_length, K)
% COMPUTE_STABILITY
% Cluster stability via bootstrap and leave-one-patient-out CV.

    min_contacts = 10;
    valid_patients = find(feats_length >= min_contacts);
    n_valid        = length(valid_patients);

    ARI_vals_LOPO  = zeros(n_valid, 1);

    % Bootstrap on FULL dataset (independent of patient CV)
    n_bootstrap   = 100;
    bootstrap_ARIs = zeros(n_bootstrap, 1);
    N             = size(normalized_data, 1);

    fprintf('Running LOPO CV (%d patients) + Bootstrap (%d reps)\n', ...
            n_valid, n_bootstrap);

    % 1. Bootstrap analysis (full dataset)
    fprintf('Bootstrap progress: ');
    for b = 1:n_bootstrap
        % Bootstrap sample (with replacement)
        boot_idx = randsample(N, N, true);
        X_boot   = normalized_data(boot_idx, :);

        % PCA + k-means
        [~, score_boot, ~, ~, explained_boot] = pca(X_boot, 'Rows', 'all');
        idx_boot = find(cumsum(explained_boot) > 95, 1);
        pca_boot = score_boot(:, 1:idx_boot);

        clust_boot = kmeans(pca_boot, K, 'Replicates', 10, 'EmptyAction', 'singleton');

        % ARI with original clustering (use boot_idx mapping)
        bootstrap_ARIs(b) = rand_index(clust_idx(boot_idx), clust_boot, 'adjusted');

        if mod(b, 20) == 0
            fprintf('%d ', b);
        end
    end
    fprintf('\n');

    % 2. Leave-One-Patient-Out (LOPO) CV analysis
    for p = 1:n_valid
        pat_no = valid_patients(p);

        train_idx = patient_id ~= pat_no;
        test_idx  = patient_id == pat_no;

        Xtrain = normalized_data(train_idx, :);
        Xtest  = normalized_data(test_idx, :);

        if size(Xtrain, 1) < K * 10
            ARI_vals_LOPO(p) = NaN;
            continue;
        end

        % PCA on training only
        [coeff_cv, score_cv, ~, ~, explained_cv] = pca(Xtrain, 'Rows', 'all');
        idx_cv = find(cumsum(explained_cv) > 95, 1);
        pca_train = score_cv(:, 1:idx_cv);

        % Project test data
        Xtrain_mean = mean(Xtrain, 1);
        pca_test    = (Xtest - Xtrain_mean) * coeff_cv(:, 1:idx_cv);

        % k-means on training only
        clust_idx_train = kmeans(pca_train, K, 'Replicates', 10, 'EmptyAction', 'singleton');

        % Cluster centroids
        centroids = zeros(K, idx_cv);
        for k = 1:K
            centroids(k, :) = mean(pca_train(clust_idx_train == k, :), 1);
        end

        % Assign test points to nearest centroid
        D = pdist2(pca_test, centroids);
        [~, clust_idx_test] = min(D, [], 2);

        % ARI on test patient vs original clustering
        orig_test_labels   = clust_idx(test_idx);
        ARI_vals_LOPO(p) = rand_index(orig_test_labels(:), clust_idx_test(:), 'adjusted');
    end

    % Package results
    cv_results = struct();

    valid_ARI_LOPO = ARI_vals_LOPO(~isnan(ARI_vals_LOPO));
    cv_results.LOPO_mean_ARI   = mean(valid_ARI_LOPO);
    cv_results.LOPO_std_ARI    = std(valid_ARI_LOPO);
    cv_results.LOPO_n_patients = length(valid_ARI_LOPO);
    cv_results.LOPO_ARI_vals   = valid_ARI_LOPO;

    cv_results.bootstrap_mean_ARI = mean(bootstrap_ARIs);
    cv_results.bootstrap_std_ARI  = std(bootstrap_ARIs);
    cv_results.bootstrap_ARI_vals = bootstrap_ARIs;

    cv_results.original_full_labels = clust_idx;
    cv_results.patient_id           = patient_id;

    % Summary printout
    fprintf('\n=== STABILITY SUMMARY ===\n');
    fprintf('LOPO CV (n=%d pts):  %.3f ± %.3f\n', ...
            cv_results.LOPO_n_patients, ...
            cv_results.LOPO_mean_ARI, cv_results.LOPO_std_ARI);
    fprintf('Bootstrap (n=%d):    %.3f ± %.3f\n', ...
            n_bootstrap, ...
            cv_results.bootstrap_mean_ARI, cv_results.bootstrap_std_ARI);

    if cv_results.bootstrap_mean_ARI < 0.3
        fprintf('CRITICAL: Clusters are UNSTABLE (consider K=2-3 or feature engineering)\n');
    elseif cv_results.bootstrap_mean_ARI < 0.6
        fprintf(' WARNING: Marginal stability\n');
    else
        fprintf('Clusters appear STABLE\n');
    end
end

%% CLUSTER DETAILS

function cluster_details = build_cluster_details( ...
    compiled_data, num_clusters, clust_idx, compiled_grps_labels, ...
    hippocampus_labels, patient_id, pat_data, cv_results)
% BUILD_CLUSTER_DETAILS
% Summarize cluster composition, means, and cohort breakdown.

    % Overall label frequencies
    label_tables = tabulate(categorical(compiled_grps_labels));

    % Unique region labels and numeric encoding
    [unique_labels, ~, true_labels_numeric] = unique(compiled_grps_labels);

    % Group indices per cluster and label composition
    cluster_groups        = cell(num_clusters, 1);
    label_groups          = cell(num_clusters, 1);
    label_groups_tables   = cell(num_clusters, 1);
    label_groups_counts   = cell(num_clusters, 1);
    label_groups_names    = cell(num_clusters, 1);
    label_groups_names_count = zeros(num_clusters, 1);

    for i = 1:num_clusters
        cluster_indices     = find(clust_idx == i);
        cluster_groups{i}   = cluster_indices;
        label_groups{i}     = unique_labels(true_labels_numeric(cluster_indices));
        label_groups_tables{i} = tabulate(label_groups{i});
        label_groups_counts{i} = cell2mat(label_groups_tables{i}(:, 2));
        label_groups_names{i}  = cellstr(label_groups_tables{i}(:, 1));
        label_groups_names_count(i) = length(label_groups_names{i});
    end

    % Surgical cohorts: ATL/AH vs TPA
    hipp_resected_idx = find(contains(hippocampus_labels, 'Hippocampus-Resected'));
    hipp_spared_idx   = find(contains(hippocampus_labels, 'Hippocampus-Spared'));

    hipp_resected_clust_no     = cell(num_clusters, 1);
    hipp_resected_clust_labels = cell(num_clusters, 1);
    hipp_spared_clust_no       = cell(num_clusters, 1);
    hipp_spared_clust_labels   = cell(num_clusters, 1);
    hipp_resected_clust_tables = cell(num_clusters, 1);
    hipp_spared_clust_tables   = cell(num_clusters, 1);

    for clust_no = 1:num_clusters
        % ATL/AH cohort (resected)
        [c_res, ~] = ismember(cluster_groups{clust_no}, hipp_resected_idx);
        hipp_resected_clust_no{clust_no}     = cluster_groups{clust_no}(c_res);
        hipp_resected_clust_labels{clust_no} = label_groups{clust_no}(c_res);
        hipp_resected_clust_tables{clust_no} = tabulate(hipp_resected_clust_labels{clust_no});

        % TPA cohort (spared)
        [c_sp, ~] = ismember(cluster_groups{clust_no}, hipp_spared_idx);
        hipp_spared_clust_no{clust_no}     = cluster_groups{clust_no}(c_sp);
        hipp_spared_clust_labels{clust_no} = label_groups{clust_no}(c_sp);
        hipp_spared_clust_tables{clust_no} = tabulate(hipp_spared_clust_labels{clust_no});
    end

    % Total contacts per unique label per cohort
    compiled_resected_labels = compiled_grps_labels(hipp_resected_idx);
    compiled_spared_labels   = compiled_grps_labels(hipp_spared_idx);

    [unique_resected_labels, ~, ~] = unique(compiled_resected_labels);
    [unique_spared_labels, ~, ~]   = unique(compiled_spared_labels);

    % Mean temporal trend per cluster
    cluster_mean = zeros(num_clusters, size(compiled_data, 2));
    for cluster_no = 1:num_clusters
        cluster_mean(cluster_no, :) = mean(compiled_data(clust_idx == cluster_no, :));
    end

    % Package cluster details
    cluster_details = struct();

    cluster_details.cluster_mean          = cluster_mean;
    cluster_details.unique_labels         = unique_labels;
    cluster_details.true_labels_numeric   = true_labels_numeric;
    cluster_details.og_data               = compiled_data;
    cluster_details.clust_idx             = clust_idx;
    cluster_details.cluster_groups        = cluster_groups;
    cluster_details.label_groups          = label_groups;

    cluster_details.hipp_resected_clust_group  = hipp_resected_clust_no;
    cluster_details.hipp_resected_clust_labels = hipp_resected_clust_labels;
    cluster_details.hipp_spared_clust_group    = hipp_spared_clust_no;
    cluster_details.hipp_spared_clust_labels   = hipp_spared_clust_labels;

    cluster_details.resected_labels = compiled_resected_labels;
    cluster_details.spared_labels   = compiled_spared_labels;
    cluster_details.resected_groups = unique_resected_labels;
    cluster_details.spared_groups   = unique_spared_labels;

    cluster_details.labels_table            = label_tables;
    cluster_details.label_groups_tables     = label_groups_tables;
    cluster_details.hipp_resected_clust_tables = hipp_resected_clust_tables;
    cluster_details.hipp_spared_clust_tables   = hipp_spared_clust_tables;

    cluster_details.pat_data          = pat_data;
    cluster_details.cv_results        = cv_results;
    cluster_details.patient_id        = patient_id;
    cluster_details.hippocampus_labels = hippocampus_labels;
end

%% PATIENT-LEVEL CLASSIFICATION

function dataset = classify_percent_save(cluster_details, config)
% CLASSIFY_PERCENT_SAVE
% Compute per-patient proportions of contacts per (region × cluster),
% then build a flat feature table suitable for classification.

    fprintf('  Computing patient-level cluster proportions...\n');

    pat_data  = cluster_details.pat_data;
    pat_names = fieldnames(pat_data);
    pat_tot   = length(pat_names);

    % Remove patients with empty feats
    valid_pats = [];
    for i = 1:pat_tot
        if ~isempty(pat_data.(pat_names{i}).feats)
            valid_pats(end+1) = i; %#ok<AGROW>
        end
    end
    pat_names = pat_names(valid_pats);
    pat_tot   = length(pat_names);

    %clust_idx          = cluster_details.clust_idx;
    cluster_groups     = cluster_details.cluster_groups;
    %label_groups       = cluster_details.label_groups;
    hipp_resected_clust_idxs = cluster_details.hipp_resected_clust_group;
    hipp_spared_clust_idxs   = cluster_details.hipp_spared_clust_group;
    unique_labels      = cluster_details.unique_labels;
    true_labels_numeric = cluster_details.true_labels_numeric;
    labels_table       = cluster_details.labels_table; %#ok<NASGU> % kept for completeness

    n_clusters = length(cluster_groups);
    n_regions  = length(unique_labels);

    % Number of resected/spared patients based on folder structure
    res_pat_tot = length(dir(fullfile(config.input_dir, 'ATL', '*_*')));  % e.g., 28
    spa_pat_tot = pat_tot - res_pat_tot;                                  % e.g., 8

    fprintf('  %d valid patients (%d resected, %d spared)\n', ...
            pat_tot, res_pat_tot, spa_pat_tot);

    % === Patient information structure ===
    pat_information = struct();
    pat_label_count = zeros(2, pat_tot);
    count           = 0;

    for pat_no = 1:pat_tot
        if isempty(pat_data.(pat_names{pat_no}).feats)
            continue;
        end

        pat_label_count(1, pat_no) = size(pat_data.(pat_names{pat_no}).feats, 1);
        pat_groups{pat_no}         = pat_data.(pat_names{pat_no}).groups;

        pat_label_count(2, pat_no) = pat_label_count(1, pat_no) + count;
        count = pat_label_count(2, pat_no);

        if pat_no == 1
            init_val = 1;
        else
            init_val = pat_label_count(2, pat_no - 1) + 1;
        end

        % Per-cluster patient extraction
        pat_info = cell(1, n_clusters);

        for cluster_no = 1:n_clusters
            pat_idx = init_val:pat_label_count(2, pat_no);

            if pat_no <= res_pat_tot  % Resected cohort
                pat_hipp_resected_idx = find(ismember(hipp_resected_clust_idxs{cluster_no}, pat_idx));
                pat_label_idx = hipp_resected_clust_idxs{cluster_no}(pat_hipp_resected_idx);
            else    % Spared cohort
                pat_hipp_spared_idx = find(ismember(hipp_spared_clust_idxs{cluster_no}, pat_idx));
                pat_label_idx = hipp_spared_clust_idxs{cluster_no}(pat_hipp_spared_idx);
            end

            if ~isempty(pat_label_idx)
                pat_label = string(cluster_details.label_groups{cluster_no}(true_labels_numeric(pat_label_idx)));
                unique_group_idx_per_pat = true_labels_numeric(pat_label_idx);

                pat_info{cluster_no}.groups           = unique_labels(unique_group_idx_per_pat);
                pat_info{cluster_no}.all_instances_idx = pat_label_idx;
                pat_info{cluster_no}.all_instances    = pat_label;
                pat_info{cluster_no}.groups_idx       = unique_group_idx_per_pat;
            else
                pat_info{cluster_no}.groups     = "";
                pat_info{cluster_no}.groups_idx = 0;
            end
        end

        pat_information.(pat_names{pat_no}) = pat_info;
    end

    % === Per-patient cluster percentages per region ===
    pat_clust_percents = cell(pat_tot, 1);

    for pat_no = 1:pat_tot
        pat_clust_percents{pat_no} = zeros(n_regions, n_clusters);

        for cluster_no = 1:n_clusters
            pat_clust_info = pat_information.(pat_names{pat_no}){cluster_no};

            if isempty(pat_clust_info.groups) || pat_clust_info.groups_idx == 0
                continue;
            end

            pat_clust_table  = tabulate(pat_clust_info.groups);
            pat_clust_counts = cell2mat(pat_clust_table(:, 2));
            pat_clust_names  = string(cellstr(pat_clust_table(:, 1)));

            for group_no = 1:length(pat_clust_names)
                if ismember(pat_clust_names(group_no), unique_labels)
                    unique_group_nos = find(contains(unique_labels, pat_clust_names(group_no)));

                    pat_clust_percents{pat_no}(unique_group_nos, cluster_no) = ...
                        pat_clust_counts(group_no) / size(pat_data.(pat_names{pat_no}).feats, 1);
                end
            end
        end
    end

    % === Reshape into flat feature vectors ===
    feat_tot      = n_regions * n_clusters;
    clust_percent = zeros(pat_tot, feat_tot);

    for pat_no = 1:pat_tot
        clust_percent(pat_no, :) = reshape(pat_clust_percents{pat_no}, 1, feat_tot);
    end

    % === Ground-truth labels ===
    gt_label = categorical([ ...
        repelem("Hipp-Resected",   res_pat_tot); ...
        repelem("Hipp-NotResected", spa_pat_tot)]');

    % === Final table ===
    var_names = arrayfun(@(i) sprintf('F%d', i), 1:feat_tot, 'UniformOutput', false);
    dataset   = array2table(clust_percent, 'VariableNames', var_names);
    dataset.Label = gt_label;

    fprintf('  → %d patients × %d features (K=%d clusters × %d regions)\n', ...
            pat_tot, feat_tot, n_clusters, n_regions);
end
