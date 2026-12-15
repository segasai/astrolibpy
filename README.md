# astrolibpy 
### This library contains a few astronomy routines that I wrote or I converted from IDL.

Author (2008-2026) Sergey Koposov

Email: skoposov __AT__ ed __DOT__ ac __DOT__ uk

The tools that may be still interesting to other users are 
* idlsave -- module for saving/restoring sets of variables in a file
* lasso_plot -- module for selecting points on the plot by drawing a contour
* clicker -- module for extracting one or many clicks coordinates from matplotlib plot
* crossmatcher -- module for x-matching a table by position with a table inside a Postgresql database
* match_lists -- x-match lists by position on the sky using kd-tree
* mpfit -- Levenberg-Marquardt fitter (converted from IDL)
* idlplot/idlplotInd -- set of wrappers for plotting in IDL style where your command has all 
  the options you want. Also allows efficient histogramming, subsetting etc



The astrolib part of this repo is probably obsolete given the existance of astropy

### Installation
```
pip install git+https://github.com/segasai/astrolibpy
```
or, for development, clone the repo and run `pip install -e .` inside it.

Use the modules as
```
from astrolibpy.idlplot import plot, tvhist2d
from astrolibpy.idlsave import idlsave
```
The installed version is in `astrolibpy.__version__`.

The old style imports (`from idlplot import tvhist2d`, `from idlsave import idlsave`, ...)
still work: they are thin aliases of the `astrolibpy.*` modules, but they are deprecated and
emit a `FutureWarning` (once per module). If you previously put the repo folders in PYTHONPATH,
remove them from there.

To run the tests: `pip install -e .[test]` and `pytest tests`.
The `crossmatcher`/`pg2hdf5` tests start a throwaway PostgreSQL server and need the q3c
extension; point `PG_BIN` at the PostgreSQL `bin` directory if `pg_config` does not find it.

### Releasing
The version comes from the git tag. To release, e.g., 0.1.1:
```
git tag -a v0.1.1 -m "astrolibpy 0.1.1" && git push origin v0.1.1
rm -rf dist && uv build
uvx twine upload dist/*
```

### License
The licensing for the programs I wrote myself is GPL3. For all other
programs (mainly converted from IDL) I guess the license is either BSD or 
they are in public domain. 
