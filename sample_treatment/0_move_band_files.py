from pathlib import Path
import shutil
import lime
import numpy as np
import pandas as pd
from support.tools import search_spectra_capers, create_backup
from pathlib import Path

# Load configuration
cfg_file = '../CAPERS_v3.toml'
capers_cfg = lime.load_cfg(cfg_file)

# Get sample information
version = capers_cfg['meta']['version']
sample = capers_cfg['meta']['sample']
field = sample.split('_')[0].split('-')[1]

# Source and destination
bands_old_folder = Path('/home/vital/Dropbox/Astrophysics/Data/CAPERS/sample/CAPERS_EGS_V0.2.2/bands')
bands_new_folder = Path(capers_cfg['file_structure']['data_folder'])/sample/'bands'

# Make folder if necessary
bands_new_folder.mkdir(parents=True, exist_ok=True)

for file_path in bands_old_folder.iterdir():
    if file_path.is_file():
        new_name = file_path.name.replace("_", "-", 1)
        shutil.copy2(file_path, bands_new_folder / new_name)