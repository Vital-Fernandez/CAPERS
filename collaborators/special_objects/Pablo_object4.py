import numpy as np
import pandas as pd
import lime

from pathlib import Path
from support.tools import read_prism_r_curve

# lime.lineDB.set_database(vacuum_waves=True)

# Load configuration
cfg_file = '../../CAPERS_v3.toml'
capers_cfg = lime.load_cfg(cfg_file)

# Get sample information
source_folder = Path(capers_cfg['file_structure']['source_folder'])

R_interpolator = read_prism_r_curve(source_folder/capers_cfg['file_structure']['prism_R_curve_file'], units_factor=10000)

folder = Path('/home/vital/Dropbox/Astrophysics/Data/CAPERS/special_objects/153965_z9_HeII_v3/')
fits_address = folder/'CAPERS-COSMOS_P6_s000153965_x1d_optext_fluxcal_OIII]corr.fits'
bands_address = folder/'CAPERS-COSMOS_P6_s000153965_x1d_optext_fluxcal_OIII]corr_bands.txt'
z_value = 8.936

spec = lime.Spectrum.from_file(fits_address, 'nirspec', redshift=z_value, id_label='s000153965_x1d_optext_fluxcal_v0.6')
spec.unit_conversion('AA', 'FLAM')
spec.res_power = R_interpolator(spec.wave_rest.data)


line_list = ['N5_1239A', 'N5_1243A', 'N4_1486A', 'C4_1548A', 'C4_1551A','He2_1640A','O3_1661A','O3_1666A',
             'C3_1907A', 'C3_1909A', 'Ne4_2422A', 'Ne4_2424A', 'Ne5_3426A', 'O2_3726A','O2_3729A', 'H1_3771A', 'H1_3798A'
             'Ne3_3869A', 'H1_3889A','He1_3889A', "Ne3_3968A", "H1_3970A", 'H1_4340A','O3_4363A', 'He1_4471A',
             'H1_4861A', "O3_5007A", "O3_4959A"]

# bands_template = spec.retrieve.lines_frame(band_vsigma=120, line_list=line_list)
# spec.plot.spectrum(bands=bands_template)
spec.check.bands(bands_address, band_vsigma=120, line_list=line_list, show_continua=True)

obj_cfg_section = 's000153965_v4'
spec.fit.frame(bands_address, fit_cfg=capers_cfg, obj_cfg_prefix=obj_cfg_section, cont_source='adjacent')

fname = './s000153965_v4/s000153965_x1d_optext_fluxcal_OIII]corr_grid.png'
spec.plot.grid(fname,show_adjacent=True)

fname = './s000153965_v4/s000153965_x1d_optext_fluxcal_OIII]corr_spec.png'
spec.plot.spectrum(fname)

fname = './s000153965_v4/s000153965_x1d_optext_fluxcal_OIII]corr_line_measurements.txt'
spec.save_frame(fname)
