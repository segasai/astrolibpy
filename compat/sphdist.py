# backward compatibility: "import sphdist" == "import astrolibpy.sphdist"
import sys, warnings, astrolibpy.sphdist
warnings.warn('"import sphdist" is deprecated, use "from astrolibpy import sphdist" or '
              '"from astrolibpy.sphdist import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.sphdist
