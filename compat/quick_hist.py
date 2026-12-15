# backward compatibility: "import quick_hist" == "import astrolibpy.quick_hist"
import sys, warnings, astrolibpy.quick_hist
warnings.warn('"import quick_hist" is deprecated, use "from astrolibpy import quick_hist" or '
              '"from astrolibpy.quick_hist import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.quick_hist
