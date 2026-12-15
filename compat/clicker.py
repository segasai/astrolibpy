# backward compatibility: "import clicker" == "import astrolibpy.clicker"
import sys, warnings, astrolibpy.clicker
warnings.warn('"import clicker" is deprecated, use "from astrolibpy import clicker" or '
              '"from astrolibpy.clicker import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.clicker
