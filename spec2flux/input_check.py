from os.path import exists


# ------------------------------
# InputCheck Class
# ------------------------------
class InputCheck(object):
    """
        This class validates all configuration parameters to ensure they are properly
        formatted and contain valid values before proceeding with spectrum analysis.
        Attributes:
            spectrum_dir (str): Path to the spectrum FITS file
            rest_dir (str): Path to the emission line REST file
            airglow_dir (str): Path to the airglow CSV file

            observation (str): Observation type (must be 'SCI')
            telescope (str): Telescope used (must be 'HST')
            instrument (str): Instrument used (must be 'STIS' or 'COS')
            grating (str): Grating type (must contain 'L' or 'M')
            resolution (str): Resolution level (must be 'HIGH' or 'LOW')
            star_name (str): Name of the target star
            min_wavelength (float): Minimum wavelength for analysis
            max_wavelength (float): Maximum wavelength for analysis

            low_res_width (float): Width on each side of line for low res data
            high_res_width (float): Width of each side of line for high res data
            group_tolerance (float): Maximum distance between blended emission lines
            noise_threshold (floar): Number of errors above continuum to be counted as emission line
            upper_limit_factot (float): Number of errors used for the upper limit of noise

            apply_smoothing (bool): Whether to apply Gaussian smoothing
            line_fit_model (str): Model for fitting emission lines (must be 'Voigt' or 'Gaussian')
            cont_fit (str): Continuum fitting method (must be 'Complete' or 'Individual')
            integration (str): Flux integration method (must be 'Model' or 'Binned')
            auto_select (bool): True to pick lines automatically, without the plots
            fresh_start (bool): Whether to start a new analysis or continue from saved data
    """
    def __init__(self, spectrum_config, line_config, analysis_config):
        """
            Initializes all values from the configuration files and validates them.
            Arguments: 
                spectrum_config (dict): Dictionary containing spectrum configuration values
                line_config(dict): Dictionary containing emission line configuration values
                analysis_config (dict): Dictionary containing analysis configuration values
            Raises:
                TypeError: If any parameter has an incorrect data type
                FileNotFoundError: If any specified file does not exist
                ValueError: If any parameter has an invalid value
        """
        # Extract from configs
        self.spectrum_dir = spectrum_config['spectrum_dir']
        self.rest_dir = spectrum_config['rest_dir']
        self.airglow_dir = spectrum_config['airglow_dir']
        self.observation = spectrum_config['observation'].upper()
        self.telescope = spectrum_config['telescope'].upper()
        self.instrument = spectrum_config['instrument'].upper()
        self.grating = spectrum_config['grating'].upper()
        self.resolution = spectrum_config['resolution'].upper()
        self.star_name = spectrum_config['star_name']
        self.min_wavelength = spectrum_config['min_wavelength']
        self.max_wavelength = spectrum_config['max_wavelength']

        self.low_res_width = line_config['low_res_width']
        self.high_res_width = line_config['high_res_width']
        self.group_tolerance = line_config['group_tolerance']
        self.noise_threshold = line_config['noise_threshold']
        self.upper_limit_factor = line_config['upper_limit_factor']

        self.apply_smoothing = analysis_config['apply_smoothing']
        self.line_fit_model = analysis_config['line_fit_model']
        self.integration = analysis_config['integration']
        self.cont_fit = analysis_config['cont_fit']
        self.auto_select = analysis_config['auto_select']
        self.fresh_start = analysis_config['fresh_start']

        # Check files
        self.check_files()

        # Check spectrum data
        self.check_spectrum_data()

        # Check booleans
        self.check_booleans()

        # Check numbers
        self.check_numbers()

        # Check continuum fit
        self.check_continuum()

        # Check the integration type
        self.check_integration()

        # Check model
        self.check_model()

    def check_files(self):
        """
            Checks if required files exist and are of the correct variable type.
            Raises:
                TypeError: If any file path is not a string
                FileNotFoundError: If any specified file does not exist
            Returns:
                None
        """
        # Initialize directories 
        dir_arr = ['spectrum_dir', 'rest_dir', 'airglow_dir'] 

        # Iterate through each directory string
        for name in dir_arr:
            value = getattr(self, name)

            # Check if directories are strings
            if not isinstance(value, str):
                raise TypeError(f"Variable {name} must be of type 'str'")

            # Check if directories exist
            if not exists(value):
                raise FileNotFoundError(f"The file for {name}: {value} does not exist")
        
    def check_spectrum_data(self):
        """
            Checks if spectrum data inputs are of correct variable types and values.
            Raises:
                TypeError: If any parameter has an incorrect data type
                ValueError: If any parameter has an invalid value
            Returns:
                None
        """
        # Intialze spectrum vars
        spec_arr = ['observation', 'telescope', 'instrument', 'grating', 'resolution', 'star_name']

        # Iterate through each spectrum variable
        for name in spec_arr:
            value = getattr(self, name)

            # Check if spectrum variables are strings
            if not isinstance(value, str):
                raise TypeError(f"Variable observation must be of type 'str'")       

        # Check if min wavelength is an int/float
        if not isinstance(self.min_wavelength, (int, float)):
            print(self.min_wavelength, type(self.min_wavelength))
            raise TypeError(f"Variable min_wavelength must be of type 'int' or 'float'")

        # Check if max wavelength is an int/float
        if not isinstance(self.max_wavelength, (int, float)):
            print(self.max_wavelength, type(self.max_wavelength))
            raise TypeError(f"Variable min_wavelength must be of type 'int' or 'float'")
        
        # Check if spectrum variables are compatible
        if self.observation != 'SCI':
            raise ValueError(f"Observation {self.observation} is not compatible")

        if self.telescope != 'HST':
            raise ValueError(f"Telescope {self.telescope} is not compatible")

        if self.instrument != 'STIS' and self.instrument != 'COS':
            raise ValueError(f"Instrument {self.instrument} is not compatible")
        
        if 'L' not in self.grating and 'M' not in self.grating:
            raise ValueError(f"Grating {self.grating} is not compatible")
        
        if self.resolution != 'HIGH' and self.resolution != 'LOW':
            raise ValueError(f"Resolution {self.resolution} is not compatible")
    
    def check_booleans(self):
        """
            Checks if input booleans are of type bool.
            Raises:
                TypeError: If any boolean parameter is not of type bool 
            Returns:
                None
        """
        # Initialize values that are booleans
        bool_arr = ['apply_smoothing', 'auto_select', 'fresh_start']

        # Iterate through all of the bools
        for name in bool_arr: 
            value = getattr(self, name)

            # Check if booleans are booleans
            if not isinstance(value, bool):
                raise TypeError(f"Variable {name} must be of type 'bool'")

    def check_numbers(self):
        """
            Checks that the line settings are positive numbers.
            Raises:
                TypeError: If a setting is not a number
                ValueError: If a setting is not greater than 0
            Returns:
                None
        """
        # Intialize number variables
        num_arr = ['low_res_width', 'high_res_width', 'group_tolerance', 'noise_threshold', 'upper_limit_factor']

        # Iterate through each variable
        for name in num_arr:
            value = getattr(self, name)

            # Check if numbers are ints/floats
            if not isinstance(value, (int, float)):
                raise TypeError(f"Variable low_res_width must be of type 'int' or 'float'")
            elif self.low_res_width <= 0:
                raise ValueError(f"Variable low_res_width must be greater than 0")
        
    def check_continuum(self):
        """
            Checks if the specified continuum fit is of correct type and value.
            Raises:
                TypeError: If the continuum fit parameter is not a string
                ValueError: If the continuum fit parameter is not an allowed value
                    
            Returns:
                None
        """
        # Check if continuum fit type is a string
        if not isinstance(self.cont_fit, str):
            raise TypeError(f"Variable cont_fit must be of type 'str'")
        
        # Check if continuum fit type is Complete or Individual
        if self.cont_fit != 'Complete' and self.cont_fit != 'Individual':
            raise ValueError(f"Continuum fit {self.cont_fit} is not compatible")

    def check_integration(self):
        """
            Checks if the specified integration method is of correct type and value.
            Raises:
                TypeError: If the integration parameter is not a string
                ValueError: If the integration parameter is not an allowed value
            Returns:
                None
        """
        # Check if integration type is a str
        if not isinstance(self.integration, str):
            raise TypeError(f"Variable integration must be of type 'str'")
        
        # Check if integration type is Model or Binned
        if self.integration != 'Model' and self.integration != 'Binned':
            raise ValueError(f"Integration method {self.integration} is not compatible")

    def check_model(self):
        """
            Checks if the model fit variable is of correct type and value.
            Raises:
                TypeError: If the model parameter is not a string
                ValueError: If the model parameter is not an allowed value   
            Returns:
                None
        """
        # Check if line model is a str
        if not isinstance(self.line_fit_model, str):
            raise TypeError(f"Variable line_fit_model must be of type 'str'")

        # Check if line model is Voigt or Gaussian
        if self.line_fit_model != 'Voigt' and self.line_fit_model != 'Gaussian':
            raise ValueError(f"Model type {self.line_fit_model} is not compatible")