# backward compatibility: "import sphere_rotate" == "import astrolibpy.sphere_rotate"
import sys, warnings, astrolibpy.sphere_rotate
warnings.warn('"import sphere_rotate" is deprecated, use "from astrolibpy import sphere_rotate" or '
              '"from astrolibpy.sphere_rotate import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.sphere_rotate
