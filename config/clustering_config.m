function config = clustering_config()
config.input_dir = fullfile('..', 'output', 'ATL_TPA');
config.atlas_dir = fullfile('..', 'data', 'atlases');
config.csv_output_dir = fullfile('..', 'output', 'clustering_csvs');
config.vep_file = 'seeg_contacts_corrected_TP_amyg.xlsx';
config.feature_fields = {'h0','h_min','h_max','MFW','Dh_min','Dh_max','Dh_diff','L','R','S_diff','Hq'};
end
