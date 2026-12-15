# backward compatibility: "import readcol" == "import astrolibpy.readcol"
import sys, warnings, astrolibpy.readcol
warnings.warn('"import readcol" is deprecated, use "from astrolibpy import readcol" or '
              '"from astrolibpy.readcol import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.readcol
