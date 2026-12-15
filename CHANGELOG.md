# Changelog

## 0.1.1 (2026-12-15)
- The version number now comes from the git tag (`hatch-vcs`) instead of `pyproject.toml`.
- New `astrolibpy.__version__` gives the installed version.
- `idlsave.restore`: files in the old (version 1) format written by Python 2 failed with
  `UnicodeDecodeError`; they are now read like Python 2 files in the newer format.
- `mpfit`, `readcol`: no longer set `array.shape` in place, which numpy 2.5 deprecates and a
  future numpy will reject. `mpfit` also no longer reshapes the array returned by the
  user's fit function.

## 0.1.0 (2026-12-15)

First pip-installable release.

### Packaging
- All modules now live in a single `astrolibpy` package
  (previously the `astrolib/`, `my_utils/`, `plotting/`, `utils/` and `mpfit/` folders put on PYTHONPATH).
  Install with `pip install git+https://github.com/segasai/astrolibpy` or `pip install -e .`.
- New import style: `from astrolibpy.idlplot import plot`, `from astrolibpy.idlsave import idlsave`.
- The old imports (`from idlplot import plot`, ...) still work through thin aliases
  that are installed alongside the package, but are deprecated and emit a `FutureWarning`.
  Remove the old repo folders from PYTHONPATH.
- Files written by `idlsave` before this change restore identically.
- The package metadata declares the license (`GPL-3.0-or-later`); `mpfit` keeps its own permissive notice.

### Changed
- `quick_hist` is now pure numpy (`numpy.bincount`) instead of C code compiled with cffi at
  first use. Same results and interface; about 2x slower than the C code, but still ~3x
  faster than `numpy.histogram2d`, and no compiler, cffi or setuptools are needed. The old
  pure-Python fallback (used when compilation failed) was ~25x slower.

### Removed
- `galage`, `helcorr`: contained Python 2 code and could not be imported under Python 3.
- `daycnv`, `convolve`: gave wrong results or failed under Python 3 (integer division).
- `adabinner`: returned infinite values; also removed the `adaptive`, `adaptive_thresh`
  and `adaptive_depth` options of `idlplot.plothist`, which used it.
- `astropy2pg`: required the obsolete `sqlutil` package.
- `workerpool`, `sky_plotter`, `helio_jd`, `bprecess`, `xyz`, `precess_xyz`: unused.

### Fixed
- `mpfit`: crashed when given integer starting parameters (`numpy.float` was removed from numpy).
- `mpfitexpr`: same `numpy.float` problem, through `mpfit`.
- `readcol`: the `format=` option crashed (`numpy.float`).
- `idlplot.contour`: crashed with matplotlib >= 3.9 / 3.10 (removed `cm.get_cmap`
  and `ContourSet.collections`).
- `idlplot.tvhist2d`: the low-density scatter-point option crashed (`numpy.float`).
- `sky_plotter.scatter` crashed when `ra_shift` was not given (module since removed).
- `correct_pm`: failed to import with older astropy (e.g. 5.3, the last for Python 3.9),
  because of an unused line relying on a newer astropy type.
- `quick_hist`: without `range`, every dimension used the range of the first array.
- `pg2hdf5`: uses `numpy.rec` instead of the deprecated `numpy.core.records`.
- `pg2hdf5.get`: a failing query raised a confusing `UnboundLocalError` or `AttributeError`
  (threads have no `terminate()`) instead of the database error.
- `from_hex`, `mpfitexpr`: invalid escape sequences in regular expressions
  (a `SyntaxWarning` now, an error in future Python versions).

### Tests
- New test suite in `tests/` (`pip install -e .[test]`, then `pytest tests`), run on
  GitHub Actions for Python 3.9 and 3.13:
  - every module can be imported both the new and the old way;
  - astronomy routines are checked against astropy (coordinates, precession,
    barycentric velocity, cosmology, space velocities, proper-motion corrections);
  - utilities (`quick_hist`, `idlsave`, `match_lists`, `sphere_rotate`, `rotate_pm`,
    `readcol`, `mpfitexpr`, ...) are checked against known values;
  - plotting functions in `idlplot` and `idlplotInd` are run with common options;
  - `crossmatcher` and `pg2hdf5` are run against a throwaway PostgreSQL server
    with q3c (skipped if none is found; set `PG_BIN` to its `bin` directory).
