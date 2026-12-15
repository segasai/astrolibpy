import numpy as np
import pytest


def rng():
    return np.random.default_rng(42)


def test_quick_hist_weights_and_getpos():
    from astrolibpy.quick_hist import quick_hist
    x = rng().uniform(-0.2, 1.2, size=1000)
    w = rng().uniform(size=1000)
    hh = quick_hist((x, ), range=[(0, 1)], nbins=[10], weights=w)
    assert np.allclose(hh, np.histogram(x, range=(0, 1), bins=10,
                                        weights=w)[0])
    hh, pos = quick_hist((x, ), range=[(0, 1)], nbins=[10], getPos=True)
    inside = (x >= 0) & (x < 1)
    assert np.all(pos[~inside] == -1)
    assert np.array_equal(pos[inside], np.floor(x[inside] * 10))


def test_idlsave_names_and_asdict(tmp_path):
    from astrolibpy.idlsave import idlsave
    fname = str(tmp_path / 'a.psav')
    a, b, c = 'abc', {'k': [1, 2]}, np.arange(6.).reshape(2, 3)
    idlsave.save(fname, 'a,b,c', a, b, c)
    d = idlsave.restore(fname, asdict=True)
    assert d['a'] == a and d['b'] == b and np.array_equal(d['c'], c)
    b1, = idlsave.restore(fname, 'b')
    assert b1 == b


def test_match_lists_two_neighbours():
    from astrolibpy.match_lists import match_lists
    dist, ind = match_lists([1, 1], [2, 3], [1.1, 1.2, 6], [2.1, 2.2, 10],
                            0.3, numNei=2)
    assert np.array_equal(ind, [[0, 1], [3, 3]])
    assert np.allclose(dist[0], [0.1413761, 0.28274768], atol=1e-6)
    assert np.all(~np.isfinite(dist[1]))


def test_cv_coord_roundtrip():
    from astrolibpy.cv_coord import cv_coord
    ra, dec, r = np.array([10., -170]), np.array([20., -80]), np.array([1, 3.])
    x, y, z = cv_coord(ra, dec, r, fr='sph', to='rect', degr=True)
    assert np.allclose(np.sqrt(x**2 + y**2 + z**2), r)
    assert np.allclose(cv_coord(x, y, z, fr='rect', to='sph', degr=True),
                       (ra, dec, r))


def test_sphere_rotate():
    pytest.importorskip('numexpr')
    from astrolibpy.sphere_rotate import sphere_rotate
    from astrolibpy.sphdist import sphdist
    ra, dec = rng().uniform(0, 360, 100), rng().uniform(-89, 89, 100)
    pol = dict(rapol=50., decpol=30., ra0=20.)
    phi1, phi2 = sphere_rotate(ra, dec, **pol)
    # the pole becomes phi2=90, distances are preserved, revert undoes it
    assert np.isclose(sphere_rotate(np.r_[50.], np.r_[30.], **pol)[1], 90)
    assert np.allclose(sphdist(ra[0], dec[0], ra[1:], dec[1:]),
                       sphdist(phi1[0], phi2[0], phi1[1:], phi2[1:]))
    ra2, dec2 = sphere_rotate(phi1, phi2, revert=True, **pol)
    assert np.allclose(sphdist(ra, dec, ra2, dec2), 0, atol=1e-8)


def test_rotate_pm_vs_finite_difference():
    pytest.importorskip('numexpr')
    from astrolibpy.sphere_rotate import sphere_rotate
    from astrolibpy.rotate_pm import rotate_pm
    ra, dec = rng().uniform(0, 360, 20), rng().uniform(-80, 80, 20)
    pmra, pmdec = rng().normal(size=(2, 20))
    pol = dict(rapol=50., decpol=30., ra0=20.)
    mu1, mu2 = rotate_pm(ra, dec, pmra, pmdec, **pol)
    # move the stars by a tiny step along their proper motion
    eps = 1e-6
    ra1 = ra + eps * pmra / np.cos(np.deg2rad(dec))
    dec1 = dec + eps * pmdec
    p1a, p2a = sphere_rotate(ra, dec, **pol)
    p1b, p2b = sphere_rotate(ra1, dec1, **pol)
    dphi1 = (p1b - p1a + 180) % 360 - 180
    assert np.allclose(mu1, dphi1 * np.cos(np.deg2rad(p2a)) / eps, atol=1e-4)
    assert np.allclose(mu2, (p2b - p2a) / eps, atol=1e-4)


def test_from_hex():
    from astrolibpy.from_hex import from_hex
    assert np.allclose(from_hex(['12:30:00', '-00:30:36', ' 1:02:03.5']),
                       [12.5, -0.51, 1 + 2 / 60. + 3.5 / 3600])


def test_readcol_numeric(tmp_path):
    from astrolibpy.readcol import readcol
    f = tmp_path / 't.txt'
    f.write_text('1 2.5\n3 4.5\n')
    a, b = readcol(str(f))
    assert np.allclose(a, [1, 3]) and np.allclose(b, [2.5, 4.5])


def test_readcol_format(tmp_path):
    from astrolibpy.readcol import readcol
    f = tmp_path / 't.txt'
    f.write_text('1 2.5 abc\n3 4.5 def\n')
    a, b, c = readcol(str(f), format='I,D,S')
    assert list(a) == [1, 3] and list(c) == [b'abc', b'def']


def test_wav2rgb():
    from astrolibpy.wav2RGB import wav2RGB
    assert wav2RGB(6500) == '#ff0000'
    assert wav2RGB(3000) == '#000000'  # not visible
    for w in range(3800, 7800, 100):
        assert len(wav2RGB(w)) == 7


def test_mpfitexpr_line():
    from astrolibpy.mpfitexpr import mpfitexpr
    x = np.linspace(0, 10, 50)
    y = 1 + 2 * x + rng().normal(size=50) * 0.01
    p, yfit = mpfitexpr('p[0]+p[1]*x', x, y, np.full(50, 0.01), [0, 1])
    assert np.allclose(p, [1, 2], atol=0.02)
    assert np.allclose(yfit, 1 + 2 * x, atol=0.05)


def test_table_joiner():
    pytest.importorskip('duckdb')
    pytest.importorskip('pandas')
    from astropy.table import Table
    from astrolibpy.table_joiner import join_to_left
    T1 = Table({'id': [1, 2, 3]})
    T2 = Table({'id': [3, 1], 'v': [30., 10.], 'n': [300, 100]})
    R = join_to_left(T1, T2, key='id')
    assert list(R['v'][[0, 2]]) == [10, 30] and np.isnan(R['v'][1])
    assert list(R['n']) == [100, -9999, 300]


def test_idlsave_python2_file(tmp_path):
    from astrolibpy.idlsave import idlsave
    # version-1 file (a bare pickled dict) as python 2 wrote it:
    # {'a': '\xf8'} with a python 2 byte string, protocol 2
    fname = tmp_path / 'py2.psav'
    fname.write_bytes(b'\x80\x02}q\x00U\x01aq\x01U\x01\xf8q\x02s.')
    assert idlsave.restore(str(fname), asdict=True) == {'a': '\xf8'}
