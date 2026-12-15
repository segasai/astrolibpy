# Astronomy routines checked against astropy.
# Tolerances are ~2x the differences measured when these tests were written.
import numpy as np
import pytest

ac = pytest.importorskip('astropy.coordinates')
u = pytest.importorskip('astropy.units')
from astropy.time import Time  # noqa: E402

RA = np.array([10., 150., 280.])
DEC = np.array([20., -40., 75.])
JD = 2455197.5


def sep_arcsec(a1, d1, a2, d2):
    return ac.angular_separation(a1 * u.deg, d1 * u.deg, a2 * u.deg,
                                 d2 * u.deg).to_value(u.arcsec)


def test_euler_vs_astropy_and_roundtrip():
    from astrolibpy.euler import euler
    l, b = euler(RA, DEC, 1)
    g = ac.FK5(ra=RA * u.deg, dec=DEC * u.deg).transform_to(ac.Galactic())
    assert np.all(sep_arcsec(l, b, g.l.deg, g.b.deg) < 0.02)
    for fwd, back in [(1, 2), (3, 4), (5, 6)]:
        a, d = euler(*euler(RA, DEC, fwd), back)
        assert np.all(sep_arcsec(a, d, RA, DEC) < 1e-4)


def test_precess_vs_astropy():
    from astrolibpy.precess import precess
    ra, dec = precess(RA.copy(), DEC.copy(), 2000, 1950)
    f = ac.FK5(ra=RA * u.deg,
               dec=DEC * u.deg).transform_to(ac.FK5(equinox='J1950'))
    assert np.all(sep_arcsec(ra, dec, f.ra.deg, f.dec.deg) < 0.3)
    ra2, dec2 = precess(ra, dec, 1950, 2000)
    assert np.all(sep_arcsec(ra2, dec2, RA, DEC) < 1e-3)


def test_premat_orthonormal():
    from astrolibpy.premat import premat
    m = premat(2000, 1950)
    assert np.allclose(m @ m.T, np.eye(3))
    assert np.allclose(premat(2000, 2000), np.eye(3))


def test_baryvel_vs_astropy():
    from astrolibpy.baryvel import baryvel
    vh, vb = baryvel(JD, 2000)
    _, v = ac.get_body_barycentric_posvel(
        'earth', Time(JD, format='jd', scale='tdb'))
    assert np.allclose(vb, v.xyz.to_value(u.km / u.s), atol=5e-4)


def test_cosmology_vs_astropy():
    from astropy.cosmology import FlatLambdaCDM
    from astrolibpy.lumdist import lumdist
    from astrolibpy.zang import zang
    from astrolibpy.cosmo_param import cosmo_param
    z = np.array([0.1, 1., 3.])
    c = FlatLambdaCDM(70, 0.3, Tcmb0=0)
    assert np.allclose(lumdist(z, silent=True),
                       c.luminosity_distance(z).to_value(u.Mpc), rtol=1e-8)
    assert np.allclose(zang(10., z, silent=True),
                       (10 * u.kpc * c.arcsec_per_kpc_proper(z)).to_value(
                           u.arcsec), rtol=1e-8)
    om, ol, ok, q0 = cosmo_param(0.3, 0.7)
    assert np.isclose(ok, 0) and np.isclose(q0, 0.3 / 2 - 0.7)


def _star():
    pmra, pmdec = np.array([5., -3, 1]), np.array([-2., 4, 0.5])
    rv, dist = np.array([10., -50, 100]), np.array([100., 500, 2000])  # pc
    sc = ac.SkyCoord(ra=RA * u.deg, dec=DEC * u.deg, distance=dist * u.pc,
                     pm_ra_cosdec=pmra * u.mas / u.yr,
                     pm_dec=pmdec * u.mas / u.yr,
                     radial_velocity=rv * u.km / u.s)
    return pmra, pmdec, rv, dist, sc


def test_gal_uvw_vs_astropy():
    from astrolibpy.gal_uvw import gal_uvw
    pmra, pmdec, rv, dist, sc = _star()
    U, V, W = gal_uvw(distance=dist, ra=RA, dec=DEC, pmra=pmra, pmdec=pmdec,
                      vrad=rv)
    vx, vy, vz = sc.galactic.velocity.d_xyz.to_value(u.km / u.s)
    # gal_uvw: U is positive towards the Galactic anticentre
    assert np.allclose([-U, V, W], [vx, vy, vz], atol=1e-4)


def test_correct_pm_vel_vs_astropy():
    from astrolibpy.correct_pm import correct_pm, correct_vel
    pmra, pmdec, rv, dist, sc = _star()
    par = ac.galactocentric_frame_defaults.get_from_registry(
        'v4.0')['parameters']
    gcf = ac.Galactocentric(**par)
    obs = sc.transform_to(gcf)
    # same star seen by an observer at rest in the Galactocentric frame
    rep = obs.cartesian.without_differentials().with_differentials(
        ac.CartesianDifferential(obs.velocity.d_xyz +
                                 gcf.galcen_v_sun.to_cartesian().xyz[:, None]))
    ref = gcf.realize_frame(rep).transform_to(ac.ICRS())
    cpmra, cpmdec = correct_pm(RA, DEC, pmra, pmdec, dist / 1e3)
    assert np.allclose(cpmra, ref.pm_ra_cosdec.to_value(u.mas / u.yr),
                       atol=1e-6)
    assert np.allclose(cpmdec, ref.pm_dec.to_value(u.mas / u.yr), atol=1e-6)
    assert np.allclose(correct_vel(RA, DEC, rv),
                       ref.radial_velocity.to_value(u.km / u.s), atol=1e-6)
