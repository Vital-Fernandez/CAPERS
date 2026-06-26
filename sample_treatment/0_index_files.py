import lime
import numpy as np
import pandas as pd
from support.tools import search_spectra_capers, create_backup
from pathlib import Path


# Loop through the samples
for idx_sample, sample in enumerate(['CAPERS-EGS_DR0.4', 'CAPERS-COSMOS_DR0.4', 'CAPERS-UDS_DR0.4']):

    # Load configuration
    cfg_file = '../CAPERS_v3.toml'
    capers_cfg = lime.load_cfg(cfg_file)

    # Get sample information
    version = capers_cfg['meta']['version']
    field = sample.split('_')[0].split('-')[1]

    observations_folder = Path(capers_cfg['file_structure']['observations_folder'])
    data_folder = Path(capers_cfg['file_structure']['data_folder'])
    source_folder = Path(capers_cfg['file_structure']['source_folder'])
    tables_folder = data_folder/sample/'tables'
    fits_ext_list = capers_cfg['file_structure']['fits_ext_list']
    headers_id = capers_cfg['file_structure']['headers_id']
    headers_sample = capers_cfg['file_structure']['headers_sample']
    headers_analysis = capers_cfg['file_structure']['headers_analysis']

    redshift_pname = source_folder/capers_cfg['file_structure'][f'CAPERS_FIELDS_dr0.4_redshift_file']
    yield_pname = source_folder/capers_cfg['file_structure'][f'{field}_yield_file']

    # Create day back-ups
    create_backup(tables_folder/f'{sample}_files_log.txt')

    # Load the sample data table
    redshift_df = pd.read_csv(redshift_pname, delimiter=',', index_col=0)
    redshift_df = redshift_df.loc[redshift_df.field == field]

    yield_df = pd.read_csv(yield_pname, delimiter=';', index_col=0)

    # Search the file names
    raw_spectra_list = search_spectra_capers(observations_folder/sample, ext_list=fits_ext_list)

    # Adjust the selection
    spectra_list = raw_spectra_list
    # spectra_list = review_masked_files(raw_spectra_list)

    # Empty frame for the sample data
    file_log = pd.DataFrame(columns=capers_cfg['file_structure']['headers_id']+
                                    capers_cfg['file_structure']['headers_sample']+
                                    capers_cfg['file_structure']['headers_analysis']+
                                    capers_cfg['file_structure']['headers_photometry'])

    file_log.set_index(['sample', 'id', 'pointing'], inplace=True)

    # Default values
    print(f'- Filling files log')
    for idx_spec, fits_file in enumerate(spectra_list):

        dir_parts = fits_file.parts[1:-1]
        file_dir = Path(*dir_parts)
        file_name = fits_file.name
        file_path = Path('/'.join(dir_parts[-2:]))

        name_comps = file_name.split('_')
        disp = 'prism'
        _, pointing_name = dir_parts[-1].split('-')[1].split('_')
        multipointing_check = True if (pointing_name == 'MultiPointing') or (pointing_name not in file_name) else False

        id_label = name_comps[1] if multipointing_check else name_comps[2]
        MPT_number = int(id_label[1:])
        ext = name_comps[-1][0:-5]

        file_log.loc[(sample, id_label, pointing_name), "MPT_number"] = MPT_number
        file_log.loc[(sample, id_label, pointing_name), "field"] = field
        file_log.loc[(sample, id_label, pointing_name), "disp"] = disp
        file_log.loc[(sample, id_label, pointing_name), "z_tier"] = 0
        file_log.loc[(sample, id_label, pointing_name), ext] = file_name
        file_log.loc[(sample, id_label, pointing_name), "file_path"] = file_path.as_posix()

    # Adjust and organize the dataframe
    file_log.sort_values(by=['MPT_number'], ascending=[True], inplace=True)

    # Add CAPERS photometric predictions
    MPT_list = yield_df.index.unique()
    redshift_headers  = yield_df.columns.to_numpy()
    missing_objects = []
    for MPT in MPT_list:
        idcs_obj = file_log.MPT_number == MPT
        if np.any(idcs_obj):
            for hdr in redshift_headers:
                if hdr in file_log.columns:
                    formatted_entry = str(yield_df.loc[MPT, hdr]).replace(' ','')
                    if 'flux_' not in hdr:
                        file_log.loc[idcs_obj, hdr] = formatted_entry
                    else:
                        file_log.loc[idcs_obj, hdr.lower()] = formatted_entry
        else:
            missing_objects.append(idcs_obj)

    # Add Previous redshift measurements
    redshift_df = redshift_df.loc[pd.notnull(redshift_df.z_manual)]
    redshift_df['MPT_number'] = redshift_df['MPT_number'].astype(int)
    file_log['MPT_number'] = file_log['MPT_number'].astype(int)
    for idx_old in redshift_df.index:
        sample_old, id_label, pointing, MPT_number = redshift_df.loc[idx_old, ['sample', 'id', 'pointing', 'MPT_number']]
        idx_new = ((file_log.index.get_level_values('id') == id_label) & (file_log.index.get_level_values('pointing') ==  pointing) &
                   (file_log.MPT_number == MPT_number))
        if np.any(idx_new):

            z_manual, z_centroid, z_centroid_err, zq_quality = redshift_df.loc[idx_old, ['z_manual', 'z_centroid',
                                                                                         'z_centroid_err', 'zq_quality']]
            file_log.loc[idx_new, ['z_manual', 'z_gaussian', 'z_gaussian_err']] = z_manual, z_centroid, z_centroid_err

            if pd.isnull(zq_quality):
                file_log.loc[idx_new, 'z_tier'] = 3
            else:
                file_log.loc[idx_new, 'z_tier'] = zq_quality

        else:
            print('Missing object: ')
            print(sample, id_label, pointing, MPT_number)

    # Save the log
    lime.save_frame(tables_folder/f'{sample}_files_log.txt', file_log)

