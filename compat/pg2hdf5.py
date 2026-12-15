# backward compatibility: "import pg2hdf5" == "import astrolibpy.pg2hdf5"
import sys, warnings, astrolibpy.pg2hdf5
warnings.warn('"import pg2hdf5" is deprecated, use "from astrolibpy import pg2hdf5" or '
              '"from astrolibpy.pg2hdf5 import ..."', FutureWarning)
sys.modules[__name__] = astrolibpy.pg2hdf5
