function estimate_multifractal_measures(config)
% ESTIMATE_MULTIFRACTAL_MEASURES Main pipeline for MFDFA on sEEG seizure data
%   estimate_multifractal_measures(config)
%
% Inputs:
%   config - Struct with paths, patient patterns, output settings
% 
% Example:
%   config = pipeline_config();
%   estimate_multifractal_measures(config);

%% Parse config and validate paths
if nargin < 1
    config = pipeline_config();
end

validate_config(config);

data_dir = config.data_dir;
output_dir = config.output_dir;
bipolar_pattern = config.bipolar_pattern;

%% Create output directory structure
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

%% Load and process patients
fprintf('Loading %s\n', data_dir);
patient_dirs = dir(fullfile(data_dir, config.patient_pattern));
fprintf('Found %d patients\n', length(patient_dirs));

for p = 1:length(patient_dirs)
    patient_name = patient_dirs(p).name;
    fprintf('Processing patient: %s\n', patient_name);
    
    patient_path = fullfile(data_dir, patient_name);
    bipolar_dirs = dir(fullfile(patient_path, bipolar_pattern));
    
    for b = 1:length(bipolar_dirs)
        seizure_name = bipolar_dirs(b).name;
        fprintf('  Seizure: %s\n', seizure_name);
        
        process_seizure(fullfile(patient_path, seizure_name), ...
                       fullfile(output_dir, patient_name, seizure_name), config);
    end
end

fprintf('Pipeline complete!\n');
end

function process_seizure(seizure_path, output_path, config)
% Process single seizure: load → window → MFDFA → save
if ~exist(output_path, 'dir')
    mkdir(output_path);
end

% Load data
data_file = fullfile(seizure_path, 'data.mat');
channel_file = fullfile(seizure_path, 'channel.mat');

if ~exist(data_file, 'file') || ~exist(channel_file, 'file')
    warning('Missing files in %s', seizure_path);
    return;
end

data = load(data_file);
channels = load(channel_file);

% Extract EEG data and time
EEG_data = data.F;
time_vec = data.Time;
channels_struct = channels.Channel;

% Run MFDFA pipeline
[feats, chan_names] = windowing5(EEG_data, channels_struct, time_vec);

% Save results
save(fullfile(output_path, 'multifractal_features.mat'), 'feats', ...
     '-v7.3', '-nocompression');
save(fullfile(output_path, 'valid_channels.mat'), 'chan_names', ...
     '-v7.3', '-nocompression');

fprintf('  Saved: %s (%d valid channels)\n', output_path, length(chan_names));
end

function validate_config(config)
required_fields = {'data_dir', 'output_dir', 'patient_pattern', 'bipolar_pattern'};
for f = required_fields
    assert(isfield(config, f{1}), 'Missing config field: %s', f{1});
end
assert(exist(config.data_dir, 'dir') == 7, 'data_dir not found');
end
