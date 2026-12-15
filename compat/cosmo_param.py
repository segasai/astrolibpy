# backward compatibility: "import cosmo_param" == "import astrolibpy.cosmo_param"
import sys, warnings, astrolibpy.cosmo_param
warnings.warn('"import cosmo_param" is deprecated, use "from astrolibpy import cosmo_param" or '
              '"from astrolibpy.cosmo_param import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.cosmo_param
