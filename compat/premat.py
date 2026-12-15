# backward compatibility: "import premat" == "import astrolibpy.premat"
import sys, warnings, astrolibpy.premat
warnings.warn('"import premat" is deprecated, use "from astrolibpy import premat" or '
              '"from astrolibpy.premat import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.premat
