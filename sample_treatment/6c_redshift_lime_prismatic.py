import lime
from pathlib import Path
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt, rc_context


lime.theme.set_style('dark')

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

# Save the file
z_table_pname = source_folder/'summary'/'CAPERS_v0.4_FIELDS_LineRedshifts_v5.csv'
z_df = lime.load_frame(z_table_pname)
print(z_df)


flag_order = [9., 1., 2., 3., 4.]
cmap = plt.cm.viridis
flag_colors = {flag: cmap(i / (len(flag_order) - 1)) for i, flag in enumerate(flag_order)}
flag_labels = {flag: f'Flag {int(flag)}' for flag in flag_order}

for field in ['COSMOS', 'EGS']:
    idcs_valid = (z_df["z_prismatic"] != -99) & (z_df["z_flag_prismatic"] != 0) & pd.notnull(z_df["z_centroid"])
    field_df = z_df.loc[(z_df.field == field) & idcs_valid]
    idcs_miss_match = ~np.isclose(field_df.z_prismatic, field_df.z_centroid, rtol=0.05, atol=0)
    n_outliers = idcs_miss_match.sum()
    with rc_context(lime.theme.fig_defaults()):
        fig, ax = plt.subplots(figsize=(6, 6))
        for flag in flag_order:
            group = field_df[field_df["z_flag_prismatic"] == flag]
            ax.scatter(group.z_centroid, group.z_prismatic, alpha=0.4, s=10,
                       color=flag_colors[flag], label=flag_labels[flag])
        lims = [0, 13]
        ax.plot(lims, lims, "r--", linewidth=1)
        ax.set_xlabel("$z$ LiMe")
        ax.set_ylabel("$z$ Prismatic")
        ax.set_title(f"Prismatic vs LiMe redshifts ({field_df.index.size} galaxies, {n_outliers} outliers)")
        ax.legend(markerscale=2, title="Prismatic Flag")
        ax.set_ylim(lims)
        ax.set_xlim(lims)
        plt.tight_layout()
        # plt.show()
        plt.savefig(source_folder/'summary'/f'CAPERS_v0.4_{field}_comparison_v5.png')

        # Save the mismatch
        lime.save_frame(source_folder/'summary'/f'CAPERS_v0.4_{field}_missmatch_v5.csv', field_df.loc[idcs_miss_match])




''''
Manual adjustment: 

s000176637  3.837560  3.837560 0.005

'''