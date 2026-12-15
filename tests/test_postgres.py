# Tests of the PostgreSQL-based modules against a throwaway server.
# The server is created with initdb in a temporary directory, listens only on
# a unix socket there, and needs the q3c extension. PostgreSQL is found via
# $PG_BIN (directory with initdb, pg_ctl) or pg_config; otherwise skipped.
import os
import shutil
import subprocess

import numpy as np
import pytest

psycopg = pytest.importorskip('psycopg')


def _pg_bin():
    if os.environ.get('PG_BIN'):
        return os.environ['PG_BIN']
    if shutil.which('pg_config'):
        return subprocess.check_output(['pg_config', '--bindir'],
                                       text=True).strip()
    return None


@pytest.fixture(scope='module')
def pg(tmp_path_factory):
    bindir = _pg_bin()
    if bindir is None or not os.path.exists(os.path.join(bindir, 'initdb')):
        pytest.skip('PostgreSQL (initdb) not found; set PG_BIN')
    d = tmp_path_factory.mktemp('pg')
    data = str(d / 'data')
    # ignore PGHOST, PGUSER etc. of the user, so nothing reaches a real DB
    mp = pytest.MonkeyPatch()
    for k in [k for k in os.environ if k.startswith('PG')]:
        mp.delenv(k)
    run = lambda *a: subprocess.run(a, check=True,  # noqa: E731
                                    capture_output=True)
    run(os.path.join(bindir, 'initdb'), '-D', data, '-A', 'trust')
    run(os.path.join(bindir, 'pg_ctl'), '-D', data, '-w', '-l',
        str(d / 'log'), '-o', f"-k {d} -c listen_addresses=''", 'start')
    try:
        conn = psycopg.connect(host=str(d), dbname='postgres')
        try:
            conn.execute('create extension q3c')
        except psycopg.Error:
            pytest.skip('q3c extension is not available')
        rng = np.random.default_rng(1)
        n = 1000
        ra, dec = rng.uniform(10, 11, n), rng.uniform(-1, 0, n)
        pmra, pmdec = rng.normal(0, 100, n), rng.normal(0, 100, n)  # mas/yr
        conn.execute('create table cat (id bigint, ra double precision,'
                     ' dec double precision, pmra real, pmdec real,'
                     ' epoch real, mag real, name text)')
        with conn.cursor().copy('copy cat from stdin') as cp:
            for i in range(n):
                cp.write_row((i, ra[i], dec[i], pmra[i], pmdec[i], 2016.,
                              15 + i / 1000, f'star{i}'))
        conn.commit()
        conn.close()
        yield dict(host=str(d), db='postgres', ra=ra, dec=dec, pmra=pmra,
                   pmdec=pmdec)
    finally:
        run(os.path.join(bindir, 'pg_ctl'), '-D', data, '-m', 'fast', 'stop')
        mp.undo()


def test_crossmatcher_position(pg):
    pytest.importorskip('sqlutilpy')
    from astrolibpy import crossmatcher
    idx = np.array([5, 17, 600])
    # offset by 0.5 arcsec, plus one position with no counterpart
    ra = np.r_[pg['ra'][idx] + 0.5 / 3600, 50.]
    dec = np.r_[pg['dec'][idx], 50.]
    ids, mag = crossmatcher.doit('cat', ra, dec, 'id, mag', rad=1,
                                 host=pg['host'], db=pg['db'])
    assert list(ids) == list(idx) + [-9999]  # sqlutilpy's NULL for ints
    assert np.allclose(mag[:3], 15 + idx / 1000) and np.isnan(mag[3])
    # nothing within 0.1 arcsec
    ids2, = crossmatcher.doit('cat', ra[:1], dec[:1], 'id', rad=0.1,
                              host=pg['host'], db=pg['db'])
    assert ids2[0] != idx[0]


def test_crossmatcher_proper_motion(pg):
    pytest.importorskip('sqlutilpy')
    from astrolibpy import crossmatcher
    i = 7
    dt = 10.  # years after the catalogue epoch
    # where the star is 10 years later (small-angle approximation)
    ra = pg['ra'][i] + pg['pmra'][i] * dt / 3.6e6 / np.cos(np.deg2rad(
        pg['dec'][i]))
    dec = pg['dec'][i] + pg['pmdec'][i] * dt / 3.6e6
    kw = dict(rad=0.5, epochcol='epoch', host=pg['host'], db=pg['db'])
    ids, = crossmatcher.doit('cat', np.r_[ra], np.r_[dec], 'id',
                             epoch=2016 + dt, **kw)
    assert ids[0] == i


def test_crossmatcher_by_key(pg):
    pytest.importorskip('sqlutilpy')
    from astrolibpy import crossmatcher
    keys = np.array([3, 999, 5000])
    name, mag = crossmatcher.doit_by_key('cat', keys, 'name, mag',
                                         key_col='id', host=pg['host'],
                                         db=pg['db'])
    assert list(name[:2]) == ['star3', 'star999']
    assert np.allclose(mag[:2], [15.003, 15.999])


def test_pg2hdf5(pg, tmp_path):
    h5py = pytest.importorskip('h5py')
    from astrolibpy import pg2hdf5
    fname = str(tmp_path / 'x.h5')
    pg2hdf5.get('select id, ra, mag from cat where id < 100 order by id',
                fname, host=pg['host'], db=pg['db'])
    with h5py.File(fname) as f:
        assert list(f['id'][:]) == list(range(100))
        assert np.allclose(f['ra'][:], pg['ra'][:100])


def test_pg2hdf5_errors(pg, tmp_path):
    pytest.importorskip('h5py')
    import threading
    from astrolibpy import pg2hdf5
    kw = dict(host=pg['host'], db=pg['db'])
    nthreads = threading.active_count()
    # fails at the first fetch, before the writer thread starts
    with pytest.raises(psycopg.errors.DivisionByZero):
        pg2hdf5.get('select 1/0 as x', str(tmp_path / 'a.h5'), **kw)
    # fails after the first batch (1e6 rows) went to the writer thread
    with pytest.raises(psycopg.errors.DivisionByZero):
        pg2hdf5.get('select i, 1/(i-1000500) as x '
                    'from generate_series(1, 1100000) as i',
                    str(tmp_path / 'b.h5'), **kw)
    assert threading.active_count() == nthreads
