from pathlib import Path
import numpy as np
import pandas as pd
import lime
from lime.io import check_file_dataframe
from support.tools import (create_backup, capers_load_function, save_detection_results, read_prism_r_curve,
                           z_selection)
import imageio.v2 as imageio
from PIL import Image


np.set_printoptions(linewidth=np.inf)

lime.theme.set_style('dark')
lime.lineDB.set_database(vacuum_waves=True)

cfg_file = '../../CAPERS_v3.toml'
capers_cfg = lime.load_cfg(cfg_file)

# Get sample information
version = capers_cfg['meta']['version']
sample = 'CAPERS_EGS_V0.2.2'
pref_ext_list = capers_cfg['file_structure']['ext_1d_fits']

observations_folder = Path(capers_cfg['file_structure']['observations_folder'])
data_folder = Path(capers_cfg['file_structure']['data_folder'])
source_folder = Path(capers_cfg['file_structure']['source_folder'])

# Output directories
tables_folder = data_folder/sample/'tables'
bands_folder = data_folder/sample/'bands'
logs_folder = data_folder/sample/'line_logs'
comps_folder = data_folder/sample/'comps'

# # Spectra parameters
# prism_bands_df = lime.load_frame(source_folder/'CAPERs_lines_database.txt')
# redshift_lines = capers_cfg['lines_data']['lines_redshift']
# lines_visualize = capers_cfg['lines_data']['lines_visualize']
# R_interpolator = read_prism_r_curve(source_folder/capers_cfg['file_structure']['prism_R_curve_file'], units_factor=10000)
# redshift_bands = prism_bands_df.loc[prism_bands_df.index.isin(redshift_lines)]

norm_flux = capers_cfg['data']['norm_flux']
default_cfg_section = capers_cfg['default_prism_line_fitting']

# Load the sample table (create daily back-up if necessary)
log_address = tables_folder/f'{sample}_files_log.txt'
create_backup(log_address)
files_sample = lime.Sample(log_address, levels=["sample", "id", "pointing"], load_function=capers_load_function,
                           norm_flux=norm_flux, folder_obs=observations_folder)

# Treatment selection
start_object = 0

# Determine the objects to treat
tier_df = files_sample.frame.sort_values(by='z_UNICORN', ascending=[False])
obj_list = tier_df.index.get_level_values('id').unique()
im_folder = Path(f'./im_folder/')

in_fig = {"figure.dpi" : 350,
          "figure.figsize" : (8, 3)}

# # Loop through the objects
# counter = 0 # Do not touch this
# number_items = 500
# failing_opening = {}
# error_objects = {}
# for i, obj in enumerate(obj_list):
#
#     if counter < number_items:
#
#         # Get list of its observations and their extensions
#         idcs_obj_group = files_sample.loc[files_sample.index.get_level_values('id') == obj].index
#
#         # Loop through the observations
#         if  idcs_obj_group.size > 0:
#             for j, idx_obj in enumerate(idcs_obj_group):
#
#                 MPT = idx_obj[1]
#                 pointing = idx_obj[2]
#                 disp = files_sample.loc[idx_obj, 'disp']
#                 if pd.notnull(files_sample.loc[idx_obj, "z_UNICORN"]): z_phot = files_sample.loc[idx_obj, "z_UNICORN"]
#                 else: z_phot = files_sample.loc[idx_obj, "z_med"]
#
#                 # Redshift value
#                 z_tier, z_obj = z_selection(files_sample, idx_obj)
#
#                 # Choose the file by aperture type
#                 fname_list = files_sample.loc[idx_obj, pref_ext_list].values
#                 fname = fname_list[0] if pd.notnull(fname_list[0]) else fname_list[1]
#                 file_path = Path(files_sample.loc[idx_obj, 'file_path'])/fname
#                 fits_stem = file_path.stem
#
#                 # Load spectrum
#                 if z_tier < 2:
#                     spec = files_sample.get_spectrum(idx_obj, redshift=z_obj, file_path=file_path)
#                     spec.plot.spectrum(f'./im_folder/frame_{counter}.png', fig_cfg=in_fig)
#                     counter += 1


files = sorted(im_folder.glob("frame_*.png"))

images = []
# Pick the size of the first image as the "Master" size
first_img = Image.open(files[0])
target_size = first_img.size  # (width, height)

for file in files:
    img = Image.open(file).convert('RGB')
    if img.size != target_size:
        # Resize mismatched images to fit the first one
        img = img.resize(target_size, Image.Resampling.LANCZOS)
    images.append(np.array(img))

imageio.mimsave('./spectral_patterns_pathlib.gif', images, fps=3)