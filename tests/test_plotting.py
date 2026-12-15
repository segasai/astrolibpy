# Smoke tests: the plotting functions run with common options and draw
# something. They do not check how the plots look.
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from astrolibpy import idlplot, idlplotInd  # noqa: E402

R = np.random.default_rng(42)
X, Y = R.normal(size=(2, 2000))
Z = R.uniform(size=2000)


def test_tvhist2d():
    hh = idlplot.tvhist2d(X, Y, bins=[30, 20], xmin=-3, xmax=3, ymin=-3,
                          ymax=3, ret_hist=True)
    assert hh.shape in [(30, 20), (20, 30)]
    assert hh.sum() == ((np.abs(X) < 3) & (np.abs(Y) < 3)).sum()
    idlplot.tvhist2d(X, Y, weights=Z, zlog=True, bar=True, smooth=1)
    idlplot.tvhist2d(X, Y, statistic='mean', weights=Z, bins=[10, 10])
    assert len(plt.gca().images) == 1


def test_tvaxis_and_contour():
    im = np.outer(np.arange(10), np.arange(15)).astype(float)
    idlplot.tvaxis(im, xmin=0, xmax=1, ymin=0, ymax=2, bar=True)
    assert len(plt.gca().images) == 1
    plt.clf()
    idlplot.contour(im, nlevels=5, fill=True, label='c')
    assert len(plt.gca().collections) == 2  # filled + line contours


def test_idlplotind_subsets():
    ind = X > 0
    _, hh = idlplotInd.plothist(X, ind=ind, nbins=10, retpoints=True)
    _, hh_ref = idlplot.plothist(X[ind], nbins=10, retpoints=True)
    assert np.array_equal(hh, hh_ref)
    idlplotInd.plot(X, Y, ind=ind, ps=3)
    assert len(plt.gca().lines[0].get_xdata()) == ind.sum()
    idlplotInd.tvhist2d(X, Y, ind=ind, weights=Z)
    idlplotInd.ploterror(X, Y, Z, ind=ind)
    idlplotInd.oplot(X, Y, ind=ind)
