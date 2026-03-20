function config = pipeline_config()
%PIPELINE_CONFIG Default configuration for MFDFA pipeline

config.data_dir = fullfile('data', 'ATL_TPA');           % Input data
config.output_dir = fullfile('output', 'ATL_TPA');       % Output results
config.patient_pattern = '*_*';                          % Patient folders
config.bipolar_pattern = '*_bipolar_2';                  % Seizure folders

% Toolbox path (relative)
config.toolbox_path = fullfile('..', 'toolboxes');
end
