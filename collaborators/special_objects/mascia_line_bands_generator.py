import lime

# Load configuration file:
fname = 'nirspec_prism_cfg.toml'
cfg = lime.load_cfg(fname)

template_df = lime.lines_frame(line_list=cfg['bands_template']['line_list'], vacuum_waves=True)
lime.save_frame('nirpec_bands_frame.txt', template_df)

# Load a spectrum
fits_name = '/home/vital/Dropbox/Astrophysics/Data/CAPERS/special_objects/153965_z9_HeII/CAPERS-COSMOS_p6_s000153965_x1d_optext_v0.3.fits'
spec = lime.Spectrum.from_file(fits_name, instrument='nirspec', redshift=8.936)
spec.unit_conversion('AA', 'FLAM')
# spec.plot.spectrum(bands=template_df)

# Prepare bands for individual objects
obj_bands = spec.retrieve.lines_frame(band_vsigma=120, fit_cfg=cfg, obj_cfg_prefix='153965', ref_bands=template_df,
                                      automatic_grouping=True)

spec.plot.spectrum(bands=obj_bands, rest_frame=True, log_scale=False, ax_cfg={'title': 'Object lines table'})

# For the future line analysis (with JWST data) is recommended to set the lines database transition values in vacuum
print(lime.lineDB.frame.loc['O3_5007A', ['wavelength', 'wave_vac']])
lime.lineDB.set_database(vacuum_waves=True)
print(lime.lineDB.frame.loc['O3_5007A', ['wavelength', 'wave_vac']])
