# backward compatibility: "import precess" == "import astrolibpy.precess"
import sys, warnings, astrolibpy.precess
warnings.warn('"import precess" is deprecated, use "from astrolibpy import precess" or '
              '"from astrolibpy.precess import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.precess
