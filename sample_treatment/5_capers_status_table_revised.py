import numpy as np
import pandas as pd

import lime

from pathlib import Path
from matplotlib import pyplot as plt, rc_context
from support.tools import create_backup, capers_load_function
from pandas import read_csv
# lime.theme.set_style('dark')

# Load configuration
cfg_file = '../CAPERS_v3.toml'
capers_cfg = lime.load_cfg(cfg_file)

# Get sample information
version = capers_cfg['meta']['version']
sample = capers_cfg['meta']['sample']
pref_ext_list = capers_cfg['file_structure']['ext_1d_fits']
sample_list = capers_cfg['meta']['core_sample_list']

observations_folder = Path(capers_cfg['file_structure']['observations_folder'])
data_folder = Path(capers_cfg['file_structure']['data_folder'])
source_folder = Path(capers_cfg['file_structure']['source_folder'])
norm_flux = capers_cfg['data']['norm_flux']

file_sample_fname = source_folder/capers_cfg['file_structure']['file_sample_address']
create_backup(file_sample_fname)
files_sample = lime.Sample(file_sample_fname, levels=["sample", "id", "pointing"],  load_function=capers_load_function,
                           norm_flux=norm_flux, folder_obs=observations_folder)

flux_sample_fname =source_folder/capers_cfg['file_structure']['flux_sample_address']
create_backup(flux_sample_fname)
flux_sample = lime.Sample(flux_sample_fname, levels=["sample", "id", "file", "line"],
                        load_function=capers_load_function, norm_flux=norm_flux, folder_obs=observations_folder)

# Redshift table
z_df = lime.redshift_calculation(flux_sample, weight_parameter='profile_flux')

# Get the Objects which have issues
idcs_problems = ((z_df.z_mean < 0) | (z_df.z_mean > 15) | (z_df.z_std > 0.5))
conflicting_files = z_df.loc[idcs_problems].index.get_level_values('id').to_numpy()

print(f'Conflicting files: {conflicting_files.size} / {z_df.index.size}')
print(z_df.loc[idcs_problems, ['z_mean', 'z_std']])
print(f'- List: \n{np.sort(conflicting_files).tolist()}')

# Adjust the files
out_df = files_sample.frame
columns_dead = ['z_med', 'disp', 'alias', 'z_best',
    "n_nods_vis1", "n_nods_vis2", "n_nods_vis3", "eff_exp_time", "shutter_centering", 'Notes',
    "z_tier", "n_emission", "n_doublet", 'MSA_weight',  'z_aspect_points',  'z_bands',
    "n_cosmic-ray", "n_absorption", "n_lines", "conf_emission", "conf_doublet",
    "conf_cosmic-ray", "conf_absorption", "conf_dead-pixel", "file_path", "flux_f090w",
    "fluxerr_f090w", "flux_f105w", "fluxerr_f105w", "flux_f115w", "fluxerr_f115w",
    "flux_f125w", "fluxerr_f125w", "flux_f140w", "fluxerr_f140w", "flux_f150w",
    "fluxerr_f150w", "flux_f160w", "fluxerr_f160w", "flux_f200w", "fluxerr_f200w",
    "flux_f277w", "fluxerr_f277w", "flux_f356w", "fluxerr_f356w", "flux_f410m",
    "fluxerr_f410m", "flux_f435w", "fluxerr_f435w", "flux_f444w", "fluxerr_f444w",
    "flux_f606w", "fluxerr_f606w", "flux_f814w", "fluxerr_f814w"]

# categories = [ "white-noise", "continuum", "cosmic-ray", "emission", "doublet-em", "dead-pixel", "absorption", "doublet-abs",]

out_df = out_df.drop(columns_dead, axis=1)
out_df.rename(columns = {'z_gaussian': 'z_centroid', 'z_gaussian_err': 'z_centroid_err'}, inplace=True)
out_df['measurements_fname'] = 'no_measurements'
out_df['n_lines'] = np.nan
out_df['line_list'] = 'none'
out_df['z_centroid'] = np.nan
out_df['z_centroid_err'] = np.nan

# Loop through the measurements and store them into the table
out_df['zq_quality'] = 0
out_df['zq_quality'] = out_df['zq_quality'].astype(int)
for idx in z_df.index:
    sample, obj_id, fname = idx
    idx_target = out_df[(out_df['x1d'] == fname) | (out_df['optext'] == fname)].index
    if len(idx_target) == 1:
        out_df.loc[idx_target, ['z_centroid', 'z_centroid_err']] = z_df.loc[idx, ['z_mean', 'z_std']].to_numpy()
        out_df.loc[idx_target, 'n_lines'] = z_df.loc[idx, 'n_lines']
        out_df.loc[idx_target, 'line_list'] = z_df.loc[idx, 'lines']
        out_df.loc[idx_target, 'measurements_fname'] = z_df.loc[idx].name[2]

        # Assign the quality
        n_lines = len(z_df.loc[idx, 'lines'].split(','))
        if n_lines == 1:
            z_quality = 9
        elif n_lines >= 3:
            z_quality = 4
        else:
            z_quality = 3
        out_df.loc[idx_target, 'zq_quality'] = z_quality

    # else:
    #     raise KeyError(f'Multiple objects  for {obj_id}')

# Loop through the files with only manual measurements
mask = out_df['z_centroid'].isna() & out_df['z_manual'].notna()
idx_tier_2 = out_df[mask]
for idx_target in out_df[mask].index:
    out_df.loc[idx_target, 'zq_quality'] = 2

# Moving columns
col_data = out_df.pop('z_UNICORN')         # removes and returns the column
out_df.insert(6, 'z_UNICORN', col_data)    # inserts it at position i

# Histogram sample
title = (f'CAPERS (UDS_V0.4, COSMOS_V0.4, EGS_V0.4) line centroid redshifts\n'
         f'({out_df["z_centroid"].notnull().sum()}/{out_df.index.size} galaxies)')

idcs = out_df["z_centroid"] > 0
fig_cfg = {"figure.dpi": 350, "figure.figsize": (8, 5), 'legend.fontsize': 9, "axes.labelsize": 15,
           'xtick.labelsize': 12, 'ytick.labelsize': 15}
with rc_context(lime.theme.fig_defaults(user_fig=fig_cfg)):
    fig, ax = plt.subplots()
    ax.hist(out_df.loc[idcs, 'z_centroid'], color='#f7d560', edgecolor=lime.theme.colors['fg'])  # Customize bins as needed
    ax.set_xlabel('Redshift')  # Adding x-axis label
    ax.set_ylabel('Galaxy count')
    ax.set_title(title)  # Adding title
    plt.savefig(source_folder/'summary'/f'CAPERS_v0.4_FIELDS_LineRedshifts_v6.png', bbox_inches='tight')
    # plt.show()


# Add object notes
out_df['Notes'] = 'none'
for sample_name in ['COSMOS', 'UDS', 'EGS']:
    fname = source_folder/f'CAPERS_{sample_name}_notes.txt'
    df_notes = read_csv(fname, sep=',', header=0, index_col=0)
    for id_label in df_notes.index:
        mask = (out_df.index.get_level_values('id') == id_label) & (out_df.index.get_level_values('sample').str.contains(sample_name))
        matching_index = out_df.index[mask]
        out_df.loc[matching_index, 'Notes'] = df_notes.loc[id_label, 'Notes']
        # Or get just the matching indexes


# Add the prismatic data
out_df.insert(8, 'z_prismatic', np.nan)
out_df.insert(9, 'z_flag_prismatic', np.nan)
# out_df['z_UNICORN'], out_df['optext'] = out_df['optext'].copy(), out_df['z_UNICORN'].copy()

# Reordering columns
cols = out_df.columns.tolist()
cols[6], cols[7] = cols[7], cols[6]
out_df = out_df[cols]

for field in ['COSMOS', 'EGS']:
    prism_df = pd.read_csv(source_folder/'summary'/f'PRISMATIC_{field}_DR0.4_v1.0.csv')
    for idx in prism_df.index:
        MPT = prism_df.loc[idx, 'Galaxy']
        idcs = (out_df.field == field) & (out_df.MPT_number == MPT)
        if idcs.sum() > 0:
            out_df.loc[idcs, 'z_prismatic'] = prism_df.loc[idx, 'Assigned_Redshift']
            out_df.loc[idcs, 'z_flag_prismatic'] = prism_df.loc[idx, 'Assigned_Flag']
        if idcs.sum() == 0:
            print(f'WARNING: Mising galaxy ({idcs.sum()}) galaxy {MPT} in field {field}')

# Security checks
for field in ['COSMOS', 'EGS']:
    idcs = (out_df.field == field) & (out_df['z_prismatic'] == np.nan)
    if np.any(idcs.sum() > 0):
        print('Objects missing prismatic')
        print(out_df.loc[idcs])

# Save the file
out_file = source_folder/'summary'/'CAPERS_v0.4_FIELDS_LineRedshifts_v6.txt'
lime.save_frame(out_file, out_df)

out_file = source_folder/'summary'/'CAPERS_v0.4_FIELDS_LineRedshifts_v6.csv'
lime.save_frame(out_file, out_df)

