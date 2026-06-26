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

# Read sample database
sample_fname = source_folder/'summary'/'CAPERS_v0.4_FIELDS_LineRedshifts_v4.csv'
sample_df = lime.load_frame(sample_fname)
# sample_df = sample_df.loc[sample_df['sample'] == 'CAPERS-UDS_DR0.4']
# ['CAPERS-COSMOS_DR0.4', 'CAPERS-EGS_DR0.4', 'CAPERS-UDS_DR0.4']

conf_plot = {"figure.dpi": 200,
            "figure.figsize": [12, 6],
            "axes.titlesize": 15,
            "axes.labelsize": 14,
            "legend.fontsize": 10,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
            "font.size": 5}


z_limit = 9
x_label_list = ['Pixel', 'Flux']
z_column = ['z_aspect_xor', 'z_aspect_key']
z_other = ['z_aspect_key', 'z_aspect_xor']



with rc_context(lime.theme.fig_defaults(conf_plot)):
    fig, axes = plt.subplots(nrows=1, ncols=2, sharey=True)
    for i, z_param in enumerate(z_column):
        # Trendlines
        axes[i].plot([0, z_limit], [0, z_limit], '-', color='yellow', linewidth=0.5)

        # Data
        x, y, w = sample_df.loc[:, z_param].to_numpy(), sample_df.loc[:, 'z_manual'].to_numpy(), sample_df.loc[:, z_other[i]].to_numpy()

        not_null = ~pd.isnull(x)
        not_null_w = ~pd.isnull(y)

        idcs_match = not_null & np.isclose(x, y, rtol=0.05, equal_nan=False)
        idcs_miss  = not_null & ~idcs_match

        idcs_both_fail = not_null_w[idcs_miss] & np.isclose(x[idcs_miss], w[idcs_miss], rtol=0.05, equal_nan=False)

        # Both techniques false detection
        frac = np.round(idcs_both_fail.sum() / not_null_w.sum() * 100).astype(int)
        x_coord, y_coord = x[idcs_miss][idcs_both_fail], y[idcs_miss][idcs_both_fail]
        axes[i].scatter(x_coord, y_coord, alpha=0.5, label=f'False positive both techniques ({frac}% of {not_null_w.sum()})', color='tab:red', edgecolors='none')

        # True detection
        frac = np.round(idcs_match.sum() / not_null_w.sum() * 100).astype(int)
        x_coord, y_coord = x[idcs_match], y[idcs_match]
        axes[i].scatter(x_coord, y_coord, alpha=0.5, label=f'Correct value ({frac}% of {not_null_w.sum()})', color='tab:blue', edgecolors='none')

        # False detection (only current method wrong)
        frac = np.round((~idcs_both_fail).sum() / not_null_w.sum() * 100).astype(int)
        x_coord, y_coord = x[idcs_miss][~idcs_both_fail], y[idcs_miss][~idcs_both_fail]
        axes[i].scatter(x_coord, y_coord, alpha=0.2, label=f'Incorrect value ({frac}% of {not_null_w.sum()})', color='tab:orange', edgecolors='none')

        # Null in methodology
        meth_null = pd.isnull(x)
        frac = np.round( pd.isnull(y).sum() / pd.isnull(x).sum() * 100).astype(int)
        axes[i].scatter([], [], alpha=0.8, label=f'True no lines detections ({frac}% of {np.sum(~not_null_w)})', color='tab:grey', edgecolors='none',
                        marker='x')

        # Plot format
        axes[i].grid(True, which='both', linewidth=0.5, alpha=0.7)
        axes[i].set_xlim(0, z_limit)
        axes[i].set_ylim(0, z_limit)

        # Plot wording
        axes[i].set_xlabel(r'$z_{Aspect}$' + f' {x_label_list[i]} sum')
        if i == 0: axes[i].set_ylabel(r'$z_{true}$ (LiMe fittings)')
        axes[i].legend(loc='upper left', framealpha=1)

    fig.suptitle(f"CAPERs blind redshift comparison: {sample_df.index.size} objects", fontsize=16)
    plt.tight_layout()
    plt.show()
    # plt.savefig(f'./capers_methodology_comparison.png')


# with rc_context(lime.theme.fig_defaults(conf_plot)):
#
#     fig, axes = plt.subplots(nrows=1, ncols=2, sharey=True)
#
#     for i, z_param in enumerate(z_column):
#
#         # Trendlines
#         axes[i].plot([0, z_limit], [0, z_limit], '-', color='yellow', linewidth=0.5)
#
#         # Data
#         x, y, w = sample_df.loc[:, z_param].to_numpy(), sample_df.loc[:, 'z_manual'].to_numpy(), sample_df.loc[:, z_other[i]].to_numpy()
#         idcs_match = np.isclose(x, y, rtol=0.05)
#         not_null = np.sum(~pd.isnull(x))
#
#         idcs_miss = ~idcs_match
#         idcs_both_fail = np.isclose(x[idcs_miss], w[idcs_miss], rtol=0.05)
#
#         frac = np.round(idcs_both_fail.sum()/sample_df.index.size * 100).astype(int)
#         x_coord, y_coord = x[idcs_miss][idcs_both_fail], y[idcs_miss][idcs_both_fail]
#         axes[i].scatter(x_coord, y_coord, alpha=0.5, label=f'Both techniques false detection ({frac} %)', color='tab:red', edgecolors='none')
#
#         frac = np.round(idcs_match.sum()/sample_df.index.size * 100).astype(int)
#         x_coord, y_coord = x[idcs_match], y[idcs_match]
#         axes[i].scatter(x_coord, y_coord, alpha=0.5, label=f'True detection {frac} % ({x_label_list[i]} sum)', color='tab:blue', edgecolors='none')
#
#         frac = np.round((~idcs_both_fail).sum()/sample_df.index.size * 100).astype(int)
#         x_coord, y_coord = x[idcs_miss][~idcs_both_fail], y[idcs_miss][~idcs_both_fail]
#         axes[i].scatter(x_coord, y_coord, alpha=0.2, label=f'False detection {frac} % ({x_label_list[i]} sum)', color='tab:orange', edgecolors='none')
#
#         # Plot format
#         axes[i].grid(True, which='both', linewidth=0.5, alpha=0.7)
#         axes[i].set_xlim(0, z_limit)
#         axes[i].set_ylim(0, z_limit)
#
#         # Plot wording
#         axes[i].set_xlabel(r'$z_{Aspect}$' + f' {x_label_list[i]} sum: {not_null} measurements')
#         if i == 0: axes[i].set_ylabel(r'$z_{true}$ (CAPERs line centroids)')
#
#         axes[i].legend(loc='upper left', framealpha=1)
#
#     fig.suptitle(f"CAPERs v0.4 blind redshift comparison: {sample_df.index.size} objects", fontsize=16)
#
#     plt.tight_layout()
#     plt.show()