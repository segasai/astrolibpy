# backward compatibility: "import idlplotInd" == "import astrolibpy.idlplotInd"
import sys, warnings, astrolibpy.idlplotInd
warnings.warn('"import idlplotInd" is deprecated, use "from astrolibpy import idlplotInd" or '
              '"from astrolibpy.idlplotInd import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.idlplotInd
