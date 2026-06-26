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

for fname in ['PRISMATIC_COSMOS_DR0.4_v1.0.csv', 'PRISMATIC_EGS_DR0.4_v1.0.csv']:
    sample_df = pd.read_csv(source_folder/'summary'/fname)

    mask_valid = (sample_df["Assigned_Redshift"] != -1) & (sample_df["Assigned_Redshift"] != -99) & \
                 (sample_df["LiMe_Redshift"] != -1) & (sample_df["LiMe_Redshift"] != -99)

    plot_df = sample_df[mask_valid]

    fig, ax = plt.subplots(figsize=(6, 6))

    ax.scatter(plot_df["Assigned_Redshift"], plot_df["LiMe_Redshift"], alpha=0.4, s=10)

    lims = [plot_df[["Assigned_Redshift", "LiMe_Redshift"]].min().min(),
            plot_df[["Assigned_Redshift", "LiMe_Redshift"]].max().max()]
    ax.plot(lims, lims, "r--", linewidth=1, label="1:1")

    ax.set_xlabel("Assigned Redshift")
    ax.set_ylabel("LiMe Redshift")
    ax.set_title(f"LiMe vs Assigned Redshift (n={len(plot_df)})")
    ax.legend()
    plt.tight_layout()
    plt.show()