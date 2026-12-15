# backward compatibility: "import table_joiner" == "import astrolibpy.table_joiner"
import sys, warnings, astrolibpy.table_joiner
warnings.warn('"import table_joiner" is deprecated, use "from astrolibpy import table_joiner" or '
              '"from astrolibpy.table_joiner import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.table_joiner
