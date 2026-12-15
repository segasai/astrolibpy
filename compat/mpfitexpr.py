# backward compatibility: "import mpfitexpr" == "import astrolibpy.mpfitexpr"
import sys, warnings, astrolibpy.mpfitexpr
warnings.warn('"import mpfitexpr" is deprecated, use "from astrolibpy import mpfitexpr" or '
              '"from astrolibpy.mpfitexpr import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.mpfitexpr
