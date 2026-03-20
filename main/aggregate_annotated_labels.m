function flag = aggregate_annotated_labels(config)
% AGGREGATE_ANNOTATED_LABELS Group MFDFA features by VEP atlas labels across peri-ictal segments
%   flag = aggregate_annotated_labels(config)
%
% Inputs:
%   config - Struct with input paths, atlas files, feature fields
%
% Output:
%   flag  - 1 if successful

if nargin < 1
    config = vep_config();
end

validate_vep_config(config);

data_folder = config.input_dir;  % Results from MFDFA pipeline
atlas_dir = config.atlas_dir;
fields = config.feature_fields;

fprintf('Aggregating VEP labels from %s\n', data_folder);
patient_dirs = dir(fullfile(data_folder, '*_*'));
fprintf('Found %d patients\n', length(patient_dirs));

for pat_no = 1:length(patient_dirs)
    patient_name = patient_dirs(pat_no).name;
    fprintf('Patient %d/%d: %s\n', pat_no, length(patient_dirs), patient_name);
    
    patient_path = fullfile(data_folder, patient_name);
    bipolar_dirs = dir(fullfile(patient_path, '*_bipolar_2'));
    
    for sz_no = 1:length(bipolar_dirs)
        seizure_path = fullfile(patient_path, bipolar_dirs(sz_no).name);
        process_seizure_features(seizure_path, atlas_dir, fields, patient_name);
    end
end

flag = 1;
fprintf('VEP aggregation complete!\n');
end

function process_seizure_features(seizure_path, atlas_dir, fields, patient_name)
% Process all features for one seizure
feats_file = fullfile(seizure_path, 'multifractal_features.mat');
chan_file = fullfile(seizure_path, 'valid_channels.mat');

if ~exist(feats_file, 'file') || ~exist(chan_file, 'file')
    warning('Missing feature files in %s', seizure_path);
    return;
end

feats = load(feats_file).feats;
chans = load(chan_file).chan_names;

for field_no = 1:length(fields)
    output_dir = fullfile(seizure_path, 'Results', fields{field_no});
    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end
    
    vep_feats = vep_segmented_feat(feats, chans, fields{field_no}, ...
                                  atlas_dir, patient_name);
    
    save(fullfile(output_dir, 'vep_aggregated.mat'), 'vep_feats', ...
         '-v7.3', '-nocompression');
end
end

function validate_vep_config(config)
required = {'input_dir', 'atlas_dir', 'feature_fields', ...
           'vep_file', 'con_vep_file'};
for f = required
    assert(isfield(config, f{1}), 'Missing config.%s', f{1});
end
assert(exist(config.input_dir, 'dir') == 7, 'input_dir not found');
assert(exist(fullfile(config.atlas_dir, config.vep_file), 'file') == 2, ...
       'VEP atlas file missing');
end
