# backward compatibility: "import rotate_pm" == "import astrolibpy.rotate_pm"
import sys, warnings, astrolibpy.rotate_pm
warnings.warn('"import rotate_pm" is deprecated, use "from astrolibpy import rotate_pm" or '
              '"from astrolibpy.rotate_pm import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.rotate_pm
