# backward compatibility: "import match_lists" == "import astrolibpy.match_lists"
import sys, warnings, astrolibpy.match_lists
warnings.warn('"import match_lists" is deprecated, use "from astrolibpy import match_lists" or '
              '"from astrolibpy.match_lists import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.match_lists
