# backward compatibility: "import crossmatcher" == "import astrolibpy.crossmatcher"
import sys, warnings, astrolibpy.crossmatcher
warnings.warn('"import crossmatcher" is deprecated, use "from astrolibpy import crossmatcher" or '
              '"from astrolibpy.crossmatcher import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.crossmatcher
