function config = vep_config()
% VEP_CONFIG Configuration for VEP aggregation pipeline

config.input_dir = fullfile('..', 'output', 'ATL_TPA');     % MFDFA results
config.atlas_dir = fullfile('..', 'data', 'atlases');       % Excel files
config.vep_file = 'seeg_contacts.xlsx';
config.con_vep_file = 'seeg_contacts_groups.xlsx';

config.feature_fields = {'h0', 'h_min', 'h_max', 'MFW', ...
                        'Dh_min', 'Dh_max', 'Dh_diff', 'L', 'R', 'S_diff', 'Hq'};
end
