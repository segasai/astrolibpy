# backward compatibility: "import baryvel" == "import astrolibpy.baryvel"
import sys, warnings, astrolibpy.baryvel
warnings.warn('"import baryvel" is deprecated, use "from astrolibpy import baryvel" or '
              '"from astrolibpy.baryvel import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.baryvel
