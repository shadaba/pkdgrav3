"""Test 3 criteria from profiles.npz (analyze_halo.py): python test3_criteria.py SIDM_RUNDIR CDM_RUNDIR [T0 T1]

Over the core phase T0 <= t <= T1 Gyr (default 0.5-3.5; this halo core-collapses later at sigma/m = 1):
  1. flat core: inner log slope d ln rho / d ln r, a fit weighted by sqrt(particles per shell) over
     0.1 <= r <= 0.25 kpc (2 to 5 softening lengths; the sigma/m = 1 core is ~0.4 kpc, so a wider range
     runs past its edge). The Hernquist cusp gives -0.9 to -1.3 there; pass if > -0.5.
  2. isothermal core: log slope d ln sigma / d ln r, same weights, over 0.1 <= r <= 1 kpc. The
     Hernquist cusp gives +0.06 to +0.09; pass if |slope| < 0.03. (A max-min spread is dominated by
     the ~10% noise of shells with 20-60 particles.)
  The thresholds were set after looking at the 2026-12-13 runs (t3s1_eta, t3cdm_eta); the CDM
  control is printed beside each line, so the margin from the cusp is visible.
  3. energy: max |E(t) - E0| / |E0| over the same window from snap.log (column 3); pass if < 5e-4.
"""
import os, sys
import numpy as np

TIME_UNIT_MYR = 4.7150

def load(rundir):
    p = np.load(os.path.join(rundir, 'profiles.npz'))
    rc = np.sqrt(p['edges'][1:] * p['edges'][:-1])
    return p['t_gyr'], rc, p['rho'], p['sigma'], p['n']

def wslope(rc, y, n, lo, hi):
    s = (rc >= lo) & (rc <= hi) & (n > 0) & np.isfinite(y) & (y > 0)
    return np.polyfit(np.log(rc[s]), np.log(y[s]), 1, w=np.sqrt(n[s]))[0]

def edrift(rundir, t0, t1):
    d = np.loadtxt(os.path.join(rundir, 'snap.log'), comments='#')
    t = d[:, 0] * TIME_UNIT_MYR / 1e3
    e = (d[:, 2] - d[0, 2]) / abs(d[0, 2])
    w = (t >= t0) & (t <= t1)
    return np.abs(e[t <= t1]).max(), e[w][-1], t[w][-1]

sidm, cdm = sys.argv[1], sys.argv[2]
t0, t1 = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else (0.5, 3.5)
tS, rc, rS, sS, nS = load(sidm)
tC, _, rC, sC, nC = load(cdm)
print(f'TEST3 core phase {t0}-{t1} Gyr; rho slope 0.1-0.25 kpc; sigma slope 0.1-1 kpc (sqrt(n) weights)')
print('TEST3   t[Gyr]  rho_slope_SIDM rho_slope_CDM  sig_slope_SIDM sig_slope_CDM')
ok1 = ok2 = True
for i, t in enumerate(tS):
    if t < t0 - 1e-6 or t > t1 + 1e-6: continue
    j = np.argmin(np.abs(tC - t))
    a, b = wslope(rc, rS[i], nS[i], 0.1, 0.25), wslope(rc, rC[j], nC[j], 0.1, 0.25)
    c, d = wslope(rc, sS[i], nS[i], 0.1, 1.0), wslope(rc, sC[j], nC[j], 0.1, 1.0)
    ok1 &= a > -0.5; ok2 &= abs(c) < 0.03
    print(f'TEST3 {t:7.2f} {a:14.3f} {b:13.3f} {c:15.3f} {d:13.3f}')
emax, elast, tlast = edrift(sidm, t0, t1)
print(f'TEST3 energy: max |dE/E0| for t <= {t1} Gyr = {emax:.2e} (dE/E0 = {elast:+.2e} at {tlast:.2f} Gyr)')
print(f'TEST3 criterion 1 (flat core, rho slope > -0.5): {"PASS" if ok1 else "FAIL"}')
print(f'TEST3 criterion 2 (isothermal, |sigma slope| < 0.03): {"PASS" if ok2 else "FAIL"}')
print(f'TEST3 criterion 3 (|dE/E0| < 5e-4): {"PASS" if emax < 5e-4 else "FAIL"}')
