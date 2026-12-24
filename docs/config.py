"""
    Configuration settings for spectrum details and preferences

        spectrum_dir: Path to spectrum FITS file
        rest_dir: Path to emission line REST file
        airglow_dir: Path to airglow CSV file
        observation: Observation type ('sci' only)
        telescope: Telescope used ('hst' only)
        instrument: Instrument used ('stis' or 'cos')
        grating: Grating type
        resolution: High or low resolution ('high' or 'low')
        star_name: Name of target star
        min/max_wavelength: Wavelength range to analyze (1160/1700 default)
"""
SPECTRUM_CONFIG = {
    'spectrum_dir': 'hlsp_muscles_hst_stis_tau_ceti_e140m_v1_component-spec.fits',
    'rest_dir': 'DEM_goodlinelist.csv',
    'airglow_dir': 'airglow.csv',
    'observation': 'sci',
    'telescope': 'hst',
    'instrument': 'stis',
    'grating': 'e140m',
    'resolution': 'high',
    'star_name': 'Tau Ceti',
    'min_wavelength': 1160,
    'max_wavelength': 1700
}

"""
    Configuration settings for the emission lines

        low_res_width: Width on each side of a line for low res data, in Angstroms (5 default)
        high_res_width: Width on each side of a line for high res data, in Angstroms (0.5 default)
        group_tolerance: Maximum distance between blended emission lines, in Angstroms (6 default)
        noise_threshold: Number of errors a line's flux must be above the continuum to not be noise, 
            auto_select only (5 default)
        upper_limit_factor: Number of errors used for the upper limit of noise (3 default)
"""
LINE_CONFIG = {
    'low_res_width': 5,
    'high_res_width': 0.5,
    'group_tolerance': 6,
    'noise_threshold': 5,
    'upper_limit_factor': 3,
    'group_lines': False
}

"""
    Configuration settings for emission line fitting and analysis    

        apply_smoothing: Apply gaussian smoothing
        line_fit_model: Fitting model ('Voigt' or 'Gaussian') 
        cont_fit: Continuum fitting method ('Complete' or 'Individual')
        integration: Flux integration method ('Model' or 'Binned')
        auto_select: True to pick lines automatically, without the plots
        fresh_start: True for first run or to regenerate plots
"""
ANALYSIS_CONFIG = {
    'apply_smoothing': False,
    'line_fit_model': 'Voigt',
    'cont_fit': 'Individual',
    'integration': 'Binned',
    'auto_select': True,
    'fresh_start': True
}