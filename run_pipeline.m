%% COMPLETE sEEG Pipeline: MFDFA → VEP → CLUSTERING → PYTHON CSVs
clear; clc; close all;

repo_root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(repo_root, 'toolboxes')));
addpath(genpath(fullfile(repo_root, 'main')));
addpath(fullfile(repo_root, 'config'));

%% EDIT THESE 3 PATHS 
config.data_dir = fullfile('..', 'data', 'ATL_TPA');           % Raw EEG
config.atlas_dir = fullfile('..', 'data', 'atlases');          % Excel labels
config.results_dir = fullfile('..', 'output', 'ATL_TPA');      % MFDFA+VEP output

total_time = tic; fprintf('Starting full pipeline...\n\n');

% === STEP 1: MFDFA ===
fprintf('=== 1/3 MFDFA ===\n'); 
mfdfa_config = config; mfdfa_config.data_dir = config.data_dir;
estimate_multifractal_measures(mfdfa_config);

% === STEP 2: VEP ===
fprintf('=== 2/3 VEP Aggregation ===\n');
vep_config = config; vep_config.input_dir = config.results_dir;
aggregate_annotated_labels(vep_config);

% === STEP 3: CLUSTERING + CSVs ===
fprintf('=== 3/3 Clustering → Python CSVs ===\n');
clust_config = clustering_config();
clust_config.input_dir = config.results_dir;
clustering_pipeline(clust_config);

fprintf('\n PIPELINE COMPLETE (%.1f min)!\n', toc(total_time)/60);
fprintf('Python-ready CSVs: %s/*.csv\n', clust_config.csv_output_dir);
