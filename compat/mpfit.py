# backward compatibility: "import mpfit" == "import astrolibpy.mpfit"
import sys, warnings, astrolibpy.mpfit
warnings.warn('"import mpfit" is deprecated, use "from astrolibpy import mpfit" or '
              '"from astrolibpy.mpfit import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.mpfit
