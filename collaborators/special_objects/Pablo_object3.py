from pathlib import Path
import numpy as np
import pandas as pd
import lime

from support.tools import (create_backup, capers_load_function, save_detection_results, read_prism_r_curve,
                           z_selection)

# lime.theme.set_style('dark')
lime.lineDB.set_database(vacuum_waves=True)

# Load configuration
cfg_file = '../../CAPERS_v3.toml'
capers_cfg = lime.load_cfg(cfg_file)
#
# # Get sample information
# version = capers_cfg['meta']['version']
# sample = capers_cfg['meta']['sample']
# pref_ext_list = capers_cfg['file_structure']['ext_1d_fits']
#
# observations_folder = Path(capers_cfg['file_structure']['observations_folder'])
# data_folder = Path(capers_cfg['file_structure']['data_folder'])
source_folder = Path(capers_cfg['file_structure']['source_folder'])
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
R_interpolator = read_prism_r_curve(source_folder/capers_cfg['file_structure']['prism_R_curve_file'], units_factor=10000)
# redshift_bands = prism_bands_df.loc[prism_bands_df.index.isin(redshift_lines)]
#
#
# norm_flux = capers_cfg['data']['norm_flux']
# default_cfg_section = capers_cfg['default_prism_line_fitting']
#
# # Load the sample table (create daily back-up if necessary)
# log_address = tables_folder/f'{sample}_files_log.txt'
# create_backup(log_address)
# files_sample = lime.Sample(log_address, levels=["sample", "id", "pointing"], load_function=capers_load_function,
#                            norm_flux=norm_flux, folder_obs=observations_folder)


fits_address = '/home/vital/Dropbox/Astrophysics/Data/CAPERS/special_objects/153965_z9_HeII_v2/CAPERS-COSMOS_P6_s000153965_x1d_optext_fluxcal_v0.6.fits'
bands_address = '/home/vital/Dropbox/Astrophysics/Data/CAPERS/special_objects/153965_z9_HeII_v2/CAPERS-COSMOS_P6_s000153965_x1d_bands.txt'
z_value = 8.936

spec = lime.Spectrum.from_file(fits_address, 'nirspec', redshift=z_value, id_label='s000153965_x1d_optext_fluxcal_v0.6')
spec.unit_conversion('AA', 'FLAM')
spec.res_power = R_interpolator(spec.wave_rest.data)

# spec.plot.spectrum(bands=bands_address, rest_frame=False)
# line_list=['He2_1640A_m' 'O2_3726A_m' 'H1_3798A' 'Ne3_3869A_m' 'H1_4102A' 'H1_4340A'
#  'O3_4363A' 'He2_4686A' 'H1_4861A' 'O3_5007A' 'O3_4959A']
spec.check.bands(bands_address, default_status=False, show_continua=True, maximize=True, **capers_cfg['bands_generation_parameters'])
obj_cfg_section = 's000153965_v3'
spec.fit.frame(bands_address, fit_cfg=capers_cfg, obj_cfg_prefix=obj_cfg_section, cont_source='adjacent')
print(spec.frame.index.to_numpy())
spec.save_frame(fname='/home/vital/Dropbox/Astrophysics/Data/CAPERS/special_objects/153965_z9_HeII_v2/s000153965_v0.6_line_frame.txt')
spec.plot.grid(fname='/home/vital/Dropbox/Astrophysics/Data/CAPERS/special_objects/153965_z9_HeII_v2/s000153965_v0.6_grid.png', rest_frame=True)

# spec.plot.bands('C3_1909A')
# # # spec.plot.spectrum()
# upper_limit_cont = spec.retrieve.upper_line_limit('C3_1909A', signal_to_noise=1, err_from_bands=True)
# upper_limit_calibration = spec.retrieve.upper_line_limit('C3_1909A', signal_to_noise=1, err_from_bands=False)
# print(f'Continuum upper limit: {upper_limit_cont}')
# print(f'Calibration upper limit:  {upper_limit_calibration}')


# print(spec.frame.z_line)
# spec.save_frame('/home/vital/Downloads/s000153965_v0.3_line_measurements.txt')
# spec.plot.spectrum(output_address='/home/vital/Downloads/s000153965_v0.3_spectrum.png')
# spec.plot.grid(output_address='/home/vital/Downloads/s000153965_v0.3_grid.png')
