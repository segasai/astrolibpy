# backward compatibility: "import lasso_plot" == "import astrolibpy.lasso_plot"
import sys, warnings, astrolibpy.lasso_plot
warnings.warn('"import lasso_plot" is deprecated, use "from astrolibpy import lasso_plot" or '
              '"from astrolibpy.lasso_plot import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.lasso_plot
