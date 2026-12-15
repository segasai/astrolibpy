# backward compatibility: "import gal_uvw" == "import astrolibpy.gal_uvw"
import sys, warnings, astrolibpy.gal_uvw
warnings.warn('"import gal_uvw" is deprecated, use "from astrolibpy import gal_uvw" or '
              '"from astrolibpy.gal_uvw import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.gal_uvw
