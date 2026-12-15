# backward compatibility: "import correct_pm" == "import astrolibpy.correct_pm"
import sys, warnings, astrolibpy.correct_pm
warnings.warn('"import correct_pm" is deprecated, use "from astrolibpy import correct_pm" or '
              '"from astrolibpy.correct_pm import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.correct_pm
