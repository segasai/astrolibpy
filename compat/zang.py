# backward compatibility: "import zang" == "import astrolibpy.zang"
import sys, warnings, astrolibpy.zang
warnings.warn('"import zang" is deprecated, use "from astrolibpy import zang" or '
              '"from astrolibpy.zang import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.zang
