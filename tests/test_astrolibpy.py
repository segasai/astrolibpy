import importlib
import pkgutil
import sys

import matplotlib
matplotlib.use('Agg')
import numpy as np
import pytest

import astrolibpy

MODS = sorted(m.name for m in pkgutil.iter_modules(astrolibpy.__path__)
              if not m.name.startswith('_'))


def _import(name):
    try:
        return importlib.import_module(name)
    except ModuleNotFoundError as e:
        if e.name in MODS or e.name.startswith('astrolibpy'):
            raise  # a broken internal import, not a missing optional package
        pytest.skip(f'optional dependency {e.name} not installed')


@pytest.mark.parametrize('name', MODS)
def test_import_both_ways(name):
    # new style "from astrolibpy.X import" and old style "from X import"
    # must give the very same module object; the old style warns
    new = _import('astrolibpy.' + name)
    sys.modules.pop(name, None)  # so the shim runs (and warns) again
    with pytest.warns(FutureWarning, match=f'"import {name}" is deprecated'):
        assert _import(name) is new


def test_old_style_from_import():
    with pytest.warns(FutureWarning):
        sys.modules.pop('idlplot', None)
        from idlplot import tvhist2d
    from astrolibpy.idlplot import tvhist2d as tvhist2d_new
    assert tvhist2d is tvhist2d_new


def test_quick_hist_2d():
    from astrolibpy.quick_hist import quick_hist
    rng = np.random.default_rng(1)
    x, y = rng.uniform(size=(2, 1000))
    hh = quick_hist((x, y), range=[(0, 1), (0, 1)], nbins=[20, 10])
    ref = np.histogramdd((x, y), range=[(0, 1), (0, 1)], bins=[20, 10])[0]
    assert np.array_equal(hh, ref)
    # the default range is each array's min..max; the right edge is excluded
    y = 10 + 10 * y
    assert quick_hist((x, y), nbins=[5, 5]).sum() == 1000 - 2
    x[0] = np.nan  # NaNs are left out
    assert quick_hist((x, y), range=[(0, 1), (10, 20)]).sum() == 1000 - 1


def test_idlsave_roundtrip(tmp_path):
    from astrolibpy.idlsave import idlsave
    fname = str(tmp_path / 'x.psav')
    x, y = 2, np.arange(5)
    idlsave.save(fname, 'x,y', x, y)
    x1, y1 = idlsave.restore(fname, 'x,y')
    assert x1 == x and np.array_equal(y1, y)


def test_idlplot_smoke():
    from astrolibpy import idlplot
    rng = np.random.default_rng(1)
    x, y = rng.normal(size=(2, 1000))
    idlplot.plot(x, y, xtitle='x', ytitle='y')
    idlplot.tvhist2d(x, y, bins=[20, 20])
    idlplot.plothist(x)


def test_sphdist_and_match_lists():
    from astrolibpy.sphdist import sphdist
    from astrolibpy.match_lists import match_lists
    assert np.isclose(sphdist(0, 0, 90, 0), 90)
    assert np.isclose(sphdist(10, 89, 190, 89), 2)
    dist, ind = match_lists([1, 1], [2, 3], [1.1, 1.2, 6], [2.1, 2.2, 10],
                            0.3)
    assert ind[0] == 0 and np.isclose(dist[0], 0.1413761, atol=1e-6)
    assert ~np.isfinite(dist[1])


def test_version():
    from importlib.metadata import version, PackageNotFoundError
    try:
        expected = version('astrolibpy')
    except PackageNotFoundError:
        expected = 'unknown'
    assert astrolibpy.__version__ == expected
