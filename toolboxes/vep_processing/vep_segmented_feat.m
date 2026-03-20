function feats_vep = vep_segmented_feat(feats, chans, field_name, atlas_dir, patient_name)
% VEP_SEGMENTED_FEAT Aggregate MFDFA features by VEP atlas regions
%   feats_vep = vep_segmented_feat(feats, chans, field_name, atlas_dir, patient_name)

fields = {'h0','h_min','h_max','MFW','Dh_min','Dh_max','Dh_diff','L','R','S_diff','Hq'};
assert(ismember(field_name, fields), 'Invalid field: %s', field_name);

% Load atlases
vep_file = fullfile(atlas_dir, 'seeg_contacts.xlsx');
con_file = fullfile(atlas_dir, 'seeg_contacts_groups.xlsx');
vep_labels = readtable(vep_file, 'Sheet', patient_name);
con_ip_labels = readtable(con_file, 'Sheet', 'IpCon', 'ReadVariableNames', false);

% Initialize output table
t = array2table(NaN(size(con_ip_labels,1), 10), ...
                'RowNames', string(table2cell(con_ip_labels)), ...
                'VariableNames', {'Pre1','Pre2','Pre3','Pre4','Ictal1','Ictal2','Ictal3','Ictal4','Post1','Post2'});

% Map channels to atlas labels
atlas_labels = strings(size(chans));
resected_idx = false(size(chans));
for c = 1:length(chans)
    chan_match = strcmp(vep_labels.ChannelName, chans{c});
    if any(chan_match)
        vep_idx = find(chan_match, 1);
        atlas_labels(c) = string(vep_labels.VEP{vep_idx});
        resected_idx(c) = vep_labels.IsRSC_(vep_idx);
    end
end

% Clean and process labels
valid_mask = ~ismissing(atlas_labels);
atlas_labels = atlas_labels(valid_mask);
resected_idx = resected_idx(valid_mask);
side_labels = rename_vepsides(atlas_labels(resected_idx), atlas_labels);

% Group by unique VEP regions
unique_side_labels = unique(side_labels);
grp_labels = cellfun(@(lbl) find(contains(side_labels, lbl)), unique_side_labels, 'UniformOutput', false);

% Aggregate features across 10 peri-ictal segments (hard-coded for now)
segment_indices = define_periictal_segments(length(feats{1}.(field_name)));
seg_feats = compute_segment_features(feats, field_name, segment_indices);

% Average by VEP group
for grp_idx = 1:length(unique_side_labels)
    group_chans = grp_labels{grp_idx};
    if ~isempty(group_chans)
        conip_idx = find(con_ip_labels.Var1 == unique_side_labels{grp_idx});
        if ~isempty(conip_idx)
            t{conip_idx, :} = mean(seg_feats(group_chans, :), 1, 'omitnan');
        end
    end
end

feats_vep.t = t;
feats_vep.resected_labels = unique_side_labels(grp_resected_labels);
feats_vep.tot_labels = unique_side_labels;
end

function segment_indices = define_periictal_segments(total_length)
% Hard-coded segment boundaries - make configurable later
preictal_tot = 1:47;
ictal_tot = 48:(total_length - 12);
postictal_tot = (total_length - 11):total_length;

% 4 preictal, 4 ictal, 2 postictal quartiles
segment_indices = [compute_quartiles(preictal_tot), ...
                   compute_quartiles(ictal_tot) + length(preictal_tot), ...
                   compute_quartiles(postictal_tot)];
end
