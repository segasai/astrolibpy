# backward compatibility: "import euler" == "import astrolibpy.euler"
import sys, warnings, astrolibpy.euler
warnings.warn('"import euler" is deprecated, use "from astrolibpy import euler" or '
              '"from astrolibpy.euler import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.euler
