# astrolibpy 
[![tests](https://github.com/segasai/astrolibpy/actions/workflows/tests.yml/badge.svg?branch=master)](https://github.com/segasai/astrolibpy/actions/workflows/tests.yml)

### This library contains a few astronomy routines that I wrote or I converted from IDL.

Author (2008-2026) Sergey Koposov

Email: skoposov __AT__ ed __DOT__ ac __DOT__ uk

The tools that may be still interesting to other users are 
* [idlsave](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/idlsave.py) -- module for saving/restoring sets of variables in a file
* [lasso_plot](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/lasso_plot.py) -- module for selecting points on the plot by drawing a contour
* [clicker](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/clicker.py) -- module for extracting one or many clicks coordinates from matplotlib plot
* [crossmatcher](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/crossmatcher.py) -- module for x-matching a table by position with a table inside a Postgresql database
* [match_lists](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/match_lists.py) -- x-match lists by position on the sky using kd-tree
* [mpfit](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/mpfit.py) -- Levenberg-Marquardt fitter (converted from IDL)
* [idlplot](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/idlplot.py)/[idlplotInd](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/idlplotInd.py) -- set of wrappers for plotting in IDL style where your command has all 
  the options you want. Also allows efficient histogramming, subsetting etc

and a few other astrolib routines such as [sphdist](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/sphdist.py), [euler](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/euler.py),
solar reflex corrections [correct_pm](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/correct_pm.py), and spherical rotation [sphere_rotate](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/sphere_rotate.py)
and [rotate_pm](https://github.com/segasai/astrolibpy/blob/master/astrolibpy/rotate_pm.py).

Previously, before the existence of astropy, this repo had many IDL astrolib routines.
Now the equivalent functionality is available through astropy. A handful of old routines
are kept here for convenience.

### Installation
astrolibpy is on [PyPI](https://pypi.org/project/astrolibpy/):
```
pip install astrolibpy
```
For the latest development version use `pip install git+https://github.com/segasai/astrolibpy`.

Use the modules as
```
from astrolibpy.idlplot import plot, tvhist2d
from astrolibpy.idlsave import idlsave
```

The old style imports (`from idlplot import tvhist2d`, `from idlsave import idlsave`, ...)
still work: they are thin aliases of the `astrolibpy.*` modules, but they are deprecated and
emit a `FutureWarning` (once per module). If you previously put the repo folders in PYTHONPATH,
remove them from there.

To run the tests: `pip install -e .[test]` and `pytest tests`.

### License
The licensing for the programs I wrote myself is GPL3. For all other
programs (mainly converted from IDL) I guess the license is either BSD or 
they are in public domain. 
