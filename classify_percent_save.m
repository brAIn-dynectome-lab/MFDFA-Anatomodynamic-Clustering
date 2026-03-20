function dataset = classify_percent_save(cluster_details, config, field_name)
% CLASSIFY_PERCENT_SAVE Convert cluster_details → patient-level proportions CSV

fprintf('Computing patient-level cluster proportions...\n');

pat_data = cluster_details.pat_data;
pat_names = fieldnames(pat_data);
pat_tot = length(pat_names);

% Remove empty patients
valid_pats = [];
for i = 1:pat_tot
    if ~isempty(pat_data.(pat_names{i}).feats)
        valid_pats(end+1) = i;
    end
end
pat_names = pat_names(valid_pats);
pat_tot = length(pat_names);

n_clusters = length(cluster_details.cluster_groups);
n_regions = length(cluster_details.unique_labels);

% Compute patient-region-cluster proportions (your original logic)
pat_clust_proportions = compute_patient_proportions(cluster_details, pat_data, pat_names, n_clusters, n_regions);

% Reshape: patient × (regions × clusters)
feat_tot = n_regions * n_clusters;
clust_percent = zeros(pat_tot, feat_tot);
for pat_no = 1:pat_tot
    clust_percent(pat_no, :) = reshape(pat_clust_proportions{pat_no}, 1, feat_tot);
end

% Create labels (ATL=resected=0, TPA=spared=1)
n_atl = length(dir(fullfile(config.input_dir, 'ATL', '*_*')));
gt_label = categorical([repelem("Hipp-Resected", n_atl); repelem("Hipp-NotResected", pat_tot-n_atl)]);

% Final table
dataset = array2table(clust_percent, 'VariableNames', ...
                     arrayfun(@(i)sprintf('F%d',i), 1:feat_tot, 'UniformOutput', false));
dataset.Label = gt_label;

end
