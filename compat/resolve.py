# backward compatibility: "import resolve" == "import astrolibpy.resolve"
import sys, warnings, astrolibpy.resolve
warnings.warn('"import resolve" is deprecated, use "from astrolibpy import resolve" or '
              '"from astrolibpy.resolve import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.resolve
