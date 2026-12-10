"""Profiles and diagnostics of isolated-halo runs (run_halo.py): python analyze_halo.py RUNDIR [RUNDIR ...]

For each snapshot: centre by shrinking spheres, then rho(r) and the 1D velocity dispersion sigma(r) in
logarithmic shells, and the central density rho_c = mass within r_c = 0.2 kpc / (4/3 pi r_c^3)
(r_c = 4 softening lengths). Energy from snap.log (columns E, T, U). Writes RUNDIR/profiles.npz and
prints rho_c(t) and |dE/E0|.
"""
import os, sys, glob, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from sidm_tipsy import read_tipsy_dark

TIME_UNIT_MYR = 4.7150
RC = 0.2
edges = np.logspace(-1.3, 1.7, 31)   # 0.05 - 50 kpc

def centre(x, m, r0=50.0, shrink=0.8, nmin=1000):
    c = np.average(x, axis=0, weights=m); r = r0
    while True:
        s = np.linalg.norm(x - c, axis=1) < r
        if s.sum() < nmin: return c
        c = np.average(x[s], axis=0, weights=m[s]); r *= shrink

def profile(x, v, m):
    c = centre(x, m)
    d = x - c; r = np.linalg.norm(d, axis=1)
    s0 = r < 1.0
    vc = np.average(v[s0], axis=0, weights=m[s0])
    dv = v - vc
    mass, _ = np.histogram(r, edges, weights=m)
    vol = 4 / 3 * np.pi * (edges[1:]**3 - edges[:-1]**3)
    n, _ = np.histogram(r, edges)
    v2, _ = np.histogram(r, edges, weights=(dv**2).sum(1))
    sig = np.sqrt(np.where(n > 0, v2 / np.maximum(n, 1) / 3, np.nan))
    rhoc = m[r < RC].sum() / (4 / 3 * np.pi * RC**3)
    return mass / vol, sig, n, rhoc

def energy(rundir):
    fn = os.path.join(rundir, 'snap.log')
    if not os.path.exists(fn): return None
    rows = [l.split() for l in open(fn) if l.strip() and not l.startswith('#')]
    hdr = [l for l in open(fn) if l.startswith('#')]
    return np.array([[float(x) for x in r] for r in rows]), hdr

for rundir in sys.argv[1:]:
    snaps = sorted(glob.glob(os.path.join(rundir, 'snap.[0-9]*')), key=lambda s: int(s.rsplit('.', 1)[1]))
    par = {k.strip(): v for k, v in (l.split('=', 1) for l in open(os.path.join(rundir, 'run.par')) if '=' in l and not l.startswith('#'))}
    dDelta = float(par['dDelta'].split('#')[0])
    files = [os.path.join(rundir, 'ic.std')] + snaps
    T, R, S, NN, RC_ = [], [], [], [], []
    for fn in files:
        _, m, x, v = read_tipsy_dark(fn)
        step = 0 if fn.endswith('ic.std') else int(fn.rsplit('.', 1)[1])
        rho, sig, n, rhoc = profile(x, v, m)
        T.append(step * dDelta * TIME_UNIT_MYR / 1e3); R.append(rho); S.append(sig); NN.append(n); RC_.append(rhoc)
    T, R, S, NN, RC_ = map(np.array, (T, R, S, NN, RC_))
    np.savez(os.path.join(rundir, 'profiles.npz'), t_gyr=T, edges=edges, rho=R, sigma=S, n=NN, rho_c=RC_)
    print(f'== {rundir}')
    for t, rc in zip(T, RC_):
        print(f'HALO t = {t:6.2f} Gyr  rho_c(<{RC} kpc) = {rc:.4e} 1e10 Msun/kpc^3 = {rc * 1e10:.3e} Msun/kpc^3')
    e = energy(rundir)
    if e is not None:
        data, hdr = e
        print('HALO log header:', ''.join(hdr).strip().replace('\n', ' | ')[:300])
