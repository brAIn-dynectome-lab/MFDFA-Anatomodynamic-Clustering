function feats_vep = vep_segmented_feat(feats, chans, field_name, atlas_dir, patient_name)
% VEP_SEGMENTED_FEAT Aggregate MFDFA features by VEP atlas regions
%   feats_vep = vep_segmented_feat(feats, chans, field_name, atlas_dir, patient_name)

fields = {'h0','h_min','h_max','MFW','Dh_min','Dh_max','Dh_diff','L','R','S_diff','Hq'};
assert(ismember(field_name, fields), 'Invalid field: %s', field_name);

% Load atlases
vep_file = fullfile(atlas_dir, 'seeg_contacts.xlsx');
con_file = fullfile(atlas_dir, 'seeg_contacts_groups.xlsx'); %ipsilateral/contraleteral grouping
vep_labels = readtable(vep_file, 'Sheet', patient_name);
con_ip_labels = readtable(con_file, 'Sheet', 'IpCon', 'ReadVariableNames', false);

% Initialize output table
t = array2table(NaN(size(con_ip_labels,1), 10), ... % 10 for this dataset since there were 10 temporal segments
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


% Define peri-ictal time segments (indices) for this feature length
sz_length = size(feats{1, freq_no}(1).(field_name), 2);

[pre_segments, ictal_segments, post_segments] = define_periictal_segments(sz_length);

% Consolidate boundaries into quartiles for indexing
pre_quartiles   = pre_segments;
ictal_quartiles = ictal_segments;
post_quartiles  = post_segments;


% Compute per-channel segment-averaged features
seg_feats = struct();
temp_feat = NaN(n_chans, n_segments);

% Collecting segment [start,end] pairs as an N×2 matrix
segment_bounds = [ pre_quartiles(1:4).'      pre_quartiles(2:5).';      % 4 pre
                   ictal_quartiles(1:4).'    ictal_quartiles(2:5).';    % 4 ictal
                   post_quartiles(1:2).'     post_quartiles(2:3).'      % 2 post
];

for c = 1:n_chans
    feat_series = feats{1, freq_no}(c).(field_name);
    seg_means   = zeros(1, n_segments);
    for s = 1:n_segments
        idx = segment_bounds(s, 1):segment_bounds(s, 2);
        seg_means(s) = mean(feat_series(idx));
    end
    seg_feats(c).(field_name) = seg_means;
    temp_feat(c, :) = seg_means;
end


% Average segment features within each VEP group and write into table
max_unique_side_labels =  size(unique_side_labels,2)-1;
seg_feats_tot = NaN(max_unique_side_labels, n_segments);
unique_labels = cell(1, max_unique_side_labels);

% Average by VEP group
for grp_idx = 1:max_unique_side_labels
    seg_feats_tot(grp_idx,:) =  mean(temp_feat(grp_labels{grp_idx},:),1,'omitnan');
    unique_labels{grp_idx} = unique_side_labels{grp_idx};
    conip_idx = find(con_ip_vep_labels.Var1 == string(unique_labels(grp_idx)));
    t(conip_idx,:) = array2table(seg_feats_tot(grp_idx,:));
end

feats_vep.t = t;
feats_vep.resected_labels = unique_side_labels(grp_resected_labels);
feats_vep.tot_labels = unique_side_labels;
end

%
% Helper function: define peri-ictal segments for this dataset
function [pre_quartiles, ictal_quartiles, post_quartiles] = define_periictal_segments(total_length)
% DEFINE_PERIICTAL_SEGMENTS Compute quartile boundaries for pre-, ictal, post-epochs.
%
%   This follows the original dataset assumptions:
%   - Pre-ictal: 1:47 (2 minutes of pre-ictal in 5 s windows, 2.5 s overlap)
%   - Post-ictal: last 12 epochs (30 s) after seizure termination
%   - Ictal: remaining epochs in between.

% Pre-ictal segment 
preictal_tot        = 1:47;
preictal_tot_length = numel(preictal_tot);
pre_quartiles       = ceil([ ...
    1, ...
    preictal_tot_length/4, ...
    preictal_tot_length/2, ...
    3*preictal_tot_length/4, ...
    preictal_tot_length ...
]);

% Post-ictal starts at total_length - 12 + 1
sz_end_epoch = total_length - 12;

% Ictal segment - varies depending on the length of the seizre
ictal_tot        = 48:sz_end_epoch;
ictal_tot_length = numel(ictal_tot);

ictal_quartiles = ceil([ ...
    pre_quartiles(end) + 1, ...
    (ictal_tot_length/4) + preictal_tot_length, ...
    (ictal_tot_length/2) + preictal_tot_length, ...
    (3*ictal_tot_length/4) + preictal_tot_length, ...
    ictal_tot_length + preictal_tot_length ...
]);

% Post-ictal segment
postictal_tot        = (sz_end_epoch + 1):total_length;
postictal_tot_length = numel(postictal_tot);

post_quartiles = ceil([ ...
    ictal_quartiles(end) + 1, ...
    (postictal_tot_length/2) + (ictal_tot_length + preictal_tot_length), ...
    postictal_tot_length + ictal_tot_length + preictal_tot_length ...
]);
end