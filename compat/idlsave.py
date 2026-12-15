# backward compatibility: "import idlsave" == "import astrolibpy.idlsave"
import sys, warnings, astrolibpy.idlsave
warnings.warn('"import idlsave" is deprecated, use "from astrolibpy import idlsave" or '
              '"from astrolibpy.idlsave import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.idlsave
