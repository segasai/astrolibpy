# backward compatibility: "import lumdist" == "import astrolibpy.lumdist"
import sys, warnings, astrolibpy.lumdist
warnings.warn('"import lumdist" is deprecated, use "from astrolibpy import lumdist" or '
              '"from astrolibpy.lumdist import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.lumdist
