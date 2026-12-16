"""Test 4 (core collapse) from the snapshots of a halo run: python test4_collapse.py RUNDIR [RUNDIR ...]

Central density measures that follow the collapse inwards (code units: 1e10 Msun/kpc^3):
  rho_100  = mass of the 100 particles nearest the centre / (4/3 pi r_100^3),
  rho_0.05 = mass within 0.05 kpc / volume (4 softening lengths at eps = 12.5 pc),
  rho_0.2  = mass within 0.2 kpc / volume (the measure of analyze_halo.py).
Centre: shrinking spheres down to 200 particles. Criterion 1 of Test 4: after the core forms (minimum of
rho_100), rho_100 rises by more than 100x. Criterion 2 (max P) is in the job output; criterion 3 is energy:
|dE/E0| from snap.log column 3 (pass if < 2e-3).
"""
import os, sys, glob
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from sidm_tipsy import read_tipsy_dark

TIME_UNIT_MYR = 4.7150

def centre(x, m, r0=50.0, shrink=0.85, nmin=200):
    c = np.average(x, axis=0, weights=m); r = r0
    while True:
        s = np.linalg.norm(x - c, axis=1) < r
        if s.sum() < nmin: return c
        c = np.average(x[s], axis=0, weights=m[s]); r *= shrink

for rundir in sys.argv[1:]:
    par = {k.strip(): v for k, v in (l.split('=', 1) for l in open(os.path.join(rundir, 'run.par')) if '=' in l and not l.startswith('#'))}
    dDelta = float(par['dDelta'].split('#')[0])
    snaps = sorted(glob.glob(os.path.join(rundir, 'snap.[0-9][0-9][0-9][0-9][0-9]')), key=lambda s: int(s.rsplit('.', 1)[1]))
    rows = []
    for fn in [os.path.join(rundir, 'ic.std')] + snaps:
        _, m, x, v = read_tipsy_dark(fn)
        step = 0 if fn.endswith('ic.std') else int(fn.rsplit('.', 1)[1])
        r = np.sort(np.linalg.norm(x - centre(x, m), axis=1))
        mp = m[0]
        rho100 = 100 * mp / (4 / 3 * np.pi * r[99]**3)
        rho005 = mp * np.searchsorted(r, 0.05) / (4 / 3 * np.pi * 0.05**3)
        rho02 = mp * np.searchsorted(r, 0.2) / (4 / 3 * np.pi * 0.2**3)
        rows.append((step * dDelta * TIME_UNIT_MYR / 1e3, rho100, r[99], rho005, rho02))
    rows = np.array(rows)
    print(f'== {rundir}')
    print('TEST4  t[Gyr]   rho_100    r_100[kpc]  rho_0.05   rho_0.2')
    for t, a, b, c, d in rows:
        print(f'TEST4 {t:6.3f} {a:10.4g} {b:10.4f} {c:10.4g} {d:10.4g}')
    imin = np.argmin(rows[:, 1])
    rise = rows[imin:, 1].max() / rows[imin, 1]
    print(f'TEST4 rho_100: minimum {rows[imin, 1]:.4g} at {rows[imin, 0]:.3f} Gyr, then maximum {rows[imin:, 1].max():.4g}: rise x{rise:.1f}')
    d = np.loadtxt(os.path.join(rundir, 'snap.log'), comments='#')
    e = (d[:, 2] - d[0, 2]) / abs(d[0, 2])
    print(f'TEST4 energy: max |dE/E0| = {np.abs(e).max():.2e} (last {e[-1]:+.2e} at {d[-1, 0] * TIME_UNIT_MYR / 1e3:.3f} Gyr)')
    print(f'TEST4 criterion 1 (rho_100 rise > 100x after the core): {"PASS" if rise > 100 else "not yet"}')
    print(f'TEST4 criterion 3 (|dE/E0| < 2e-3): {"PASS" if np.abs(e).max() < 2e-3 else "FAIL"}')
