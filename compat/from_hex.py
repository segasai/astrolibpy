# backward compatibility: "import from_hex" == "import astrolibpy.from_hex"
import sys, warnings, astrolibpy.from_hex
warnings.warn('"import from_hex" is deprecated, use "from astrolibpy import from_hex" or '
              '"from astrolibpy.from_hex import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.from_hex
