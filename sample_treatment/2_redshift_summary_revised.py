import numpy as np
import pandas as pd
import lime
from support.tools import create_backup, capers_load_function, read_prism_r_curve, z_selection
from pathlib import Path

lime.theme.set_style('dark')
lime.lineDB.set_database(vacuum_waves=True)

redshift_df = lime.load_frame('/home/vital/Dropbox/Astrophysics/Data/CAPERS/source/CAPERS_FIELDS_inspected_redshifts_v0.csv')


for sample in ['CAPERS-EGS_DR0.4', 'CAPERS-COSMOS_DR0.4', 'CAPERS-UDS_DR0.4']:

    cfg_file = '../CAPERS_v3.toml'
    capers_cfg = lime.load_cfg(cfg_file)

    # Get sample information
    pref_ext_list = capers_cfg['file_structure']['ext_1d_fits']

    observations_folder = Path(capers_cfg['file_structure']['observations_folder'])
    data_folder = Path(capers_cfg['file_structure']['data_folder'])
    source_folder = Path(capers_cfg['file_structure']['source_folder'])

    # Output directories
    tables_folder = data_folder/sample/'tables'
    bands_folder = data_folder/sample/'bands'
    logs_folder = data_folder/sample/'line_logs'
    comps_folder = data_folder/sample/'comps'

    # Spectra parameters
    prism_bands_df = lime.load_frame(source_folder/'CAPERs_lines_database.txt')
    redshift_lines = capers_cfg['lines_data']['lines_redshift']
    lines_visualize = capers_cfg['lines_data']['lines_visualize']
    R_interpolator = read_prism_r_curve(source_folder/capers_cfg['file_structure']['prism_R_curve_file'], units_factor=10000)
    # redshift_bands = prism_bands_df.loc[prism_bands_df.index.isin(redshift_lines)]

    # Read lines file
    lines_fname = source_folder/'aspect_redshift_ref_table.txt'
    lines_df = lime.load_frame(lines_fname)

    lines_redshift = ['H1_1216A', 'O3_5007A', 'H1_6563A',  'S3_9530A', 'He1_10832A',  'H1_12822A', 'H1_18756A', 'H1_26259A']
    redshift_bands = lines_df.loc[lines_df.index.isin(lines_redshift)]

    norm_flux = capers_cfg['data']['norm_flux']
    default_cfg_section = capers_cfg['default_prism_line_fitting']

    # Load the sample table (create daily back-up if necessary)
    log_address = tables_folder/f'{sample}_files_log.txt'
    sample_df = lime.load_frame(log_address, levels=["sample", "id", "pointing"])


# # Load configuration
# cfg_file = '../CAPERS_v3.toml'
# capers_cfg = lime.load_cfg(cfg_file)
#
# # Get sample information
# version = capers_cfg['meta']['version']
# sample = capers_cfg['meta']['sample']
# pref_ext_list = capers_cfg['file_structure']['ext_1d_fits']
#
# observations_folder = Path(capers_cfg['file_structure']['observations_folder'])
# data_folder = Path(capers_cfg['file_structure']['data_folder'])
# source_folder = Path(capers_cfg['file_structure']['source_folder'])
#
# # Output directories
# tables_folder = data_folder/sample/'tables'
# bands_folder = data_folder/sample/'bands'
# logs_folder = data_folder/sample/'line_logs'
# comps_folder = data_folder/sample/'comps'
#
# # Spectra parameters
# prism_bands_df = lime.load_frame(source_folder/'CAPERs_lines_database.txt')
# redshift_lines = capers_cfg['lines_data']['lines_redshift']
# lines_visualize = capers_cfg['lines_data']['lines_visualize']
# R_interpolator = read_prism_r_curve(source_folder/capers_cfg['file_structure']['prism_R_curve_file'], units_factor=10000)
# redshift_bands = prism_bands_df.loc[prism_bands_df.index.isin(redshift_lines)]
#
# norm_flux = capers_cfg['data']['norm_flux']
# default_cfg_section = capers_cfg['default_prism_line_fitting']
#
# # Load the sample table (create daily back-up if necessary)
# log_address = tables_folder/f'{sample}_files_log.txt'
# create_backup(log_address)
# files_sample = lime.Sample(log_address, levels=["sample", "id", "pointing"], load_function=capers_load_function,
#                            norm_flux=norm_flux, folder_obs=observations_folder)
#
# redshift_label = 'z_aspect_key'
# n_objs = files_sample.frame.MPT_number.unique().size
# # idcs_manual = files_sample.frame['z_aspect_key'].notnull()
# idcs_manual = files_sample.frame['z_tier'] == 3
# table_df = files_sample.frame.copy()
# title = f'{sample} \n ASPECT_v0.5.2 + Manual inspection ({idcs_manual.sum()}/{n_objs} galaxies)'
#
# # Histogram
# lime.theme.set_style('dark')
# with rc_context(lime.theme.fig_defaults()):
#     fig, ax = plt.subplots(figsize=(10, 2))
#     ax.hist(table_df['z_aspect_key'], edgecolor='black', color='yellow')  # Customize bins as needed
#     ax.set_xlabel('Redshift')  # Adding x-axis label
#     ax.set_ylabel('Frequency')
#     ax.set_title(title)  # Adding title
#     plt.savefig(source_folder/f'{sample}_redshifts_inspected_v0.5_dark.png', bbox_inches='tight')
#     # plt.show()
#
# table_df['notes'] = '-'
# for target, note in capers_cfg['quality_notes'].items():
#     idx = table_df.index.get_level_values('id') == target
#     table_df.loc[idx, 'notes'] = note


# Join previous compilations
uds_2026_fname = '/home/vital/Dropbox/Astrophysics/Data/CAPERS/source/CAPERS_UDS_V0.4_automatic_redshifts_inspected_v0.5.csv'
capers_2025_fname = '/home/vital/Dropbox/Astrophysics/Data/CAPERS/source/CAPERS_fields_LineRedshifts_v0.csv'

uds_df = lime.load_frame(uds_2026_fname)
capers_df = lime.load_frame(capers_2025_fname)

column_names = np.array(["sample", "id", "field", "pointing", "MPT_number", "ra", "dec", "z_UNICORN", "z_manual", "z_centroid", "z_centroid_err", "zq_quality", "Notes"])
new_df = pd.DataFrame(columns=column_names)

for df in [capers_df, uds_df]:
    match_columns = df.columns[df.columns.isin(column_names)]
    for idx in df.index:
        idx_number = len(new_df)
        new_df.loc[idx_number, match_columns] = df.loc[idx, match_columns]
        new_df.loc[idx_number, 'field'] = df.loc[idx, 'sample'].split('_')[1]

new_df.sort_values(by=['MPT_number'], inplace=True)

fname = '/home/vital/Dropbox/Astrophysics/Data/CAPERS/source/CAPERS_FIELDS_inspected_redshifts_v0.txt'
lime.save_frame(fname, new_df)

fname = '/home/vital/Dropbox/Astrophysics/Data/CAPERS/source/CAPERS_FIELDS_inspected_redshifts_v0.csv'
lime.save_frame(fname, new_df)
# idx = df.index[df.duplicated(["col1", "col2"], keep=False)]


