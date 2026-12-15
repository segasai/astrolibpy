# backward compatibility: "import staralt" == "import astrolibpy.staralt"
import sys, warnings, astrolibpy.staralt
warnings.warn('"import staralt" is deprecated, use "from astrolibpy import staralt" or '
              '"from astrolibpy.staralt import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.staralt
