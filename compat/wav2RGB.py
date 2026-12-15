# backward compatibility: "import wav2RGB" == "import astrolibpy.wav2RGB"
import sys, warnings, astrolibpy.wav2RGB
warnings.warn('"import wav2RGB" is deprecated, use "from astrolibpy import wav2RGB" or '
              '"from astrolibpy.wav2RGB import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.wav2RGB
