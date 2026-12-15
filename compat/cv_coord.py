# backward compatibility: "import cv_coord" == "import astrolibpy.cv_coord"
import sys, warnings, astrolibpy.cv_coord
warnings.warn('"import cv_coord" is deprecated, use "from astrolibpy import cv_coord" or '
              '"from astrolibpy.cv_coord import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.cv_coord
