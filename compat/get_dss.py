# backward compatibility: "import get_dss" == "import astrolibpy.get_dss"
import sys, warnings, astrolibpy.get_dss
warnings.warn('"import get_dss" is deprecated, use "from astrolibpy import get_dss" or '
              '"from astrolibpy.get_dss import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.get_dss
