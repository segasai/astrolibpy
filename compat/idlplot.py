# backward compatibility: "import idlplot" == "import astrolibpy.idlplot"
import sys, warnings, astrolibpy.idlplot
warnings.warn('"import idlplot" is deprecated, use "from astrolibpy import idlplot" or '
              '"from astrolibpy.idlplot import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.idlplot
