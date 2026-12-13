"""Test 3 criteria from profiles.npz (analyze_halo.py): python test3_criteria.py SIDM_RUNDIR CDM_RUNDIR [T0 T1]

Over the core phase T0 <= t <= T1 Gyr (default 0.5-5; this halo core-collapses later at sigma/m = 1):
  1. flat core: inner log slope d ln rho / d ln r, a least-squares fit over 0.1 <= r <= 0.5 kpc
     (2 to 10 softening lengths). The Hernquist cusp gives about -1.2 there; pass if > -0.3.
  2. isothermal core: sigma(r) spread over 0.1 <= r <= 1 kpc, (max - min) / mean; pass if < 0.1.
     The CDM control is printed for contrast (sigma falls towards the centre of a Hernquist cusp).
  3. energy: max |E(t) - E0| / |E0| over the same window from snap.log (column 3); pass if < 5e-4.
"""
import os, sys
import numpy as np

TIME_UNIT_MYR = 4.7150

def load(rundir):
    p = np.load(os.path.join(rundir, 'profiles.npz'))
    rc = np.sqrt(p['edges'][1:] * p['edges'][:-1])
    return p['t_gyr'], rc, p['rho'], p['sigma'], p['n']

def slope(rc, rho, n):
    s = (rc >= 0.1) & (rc <= 0.5) & (n > 0)
    return np.polyfit(np.log(rc[s]), np.log(rho[s]), 1)[0]

def spread(rc, sig):
    s = (rc >= 0.1) & (rc <= 1.0) & np.isfinite(sig)
    return (sig[s].max() - sig[s].min()) / sig[s].mean()

def edrift(rundir, t0, t1):
    d = np.loadtxt(os.path.join(rundir, 'snap.log'), comments='#')
    t = d[:, 0] * TIME_UNIT_MYR / 1e3
    e = (d[:, 2] - d[0, 2]) / abs(d[0, 2])
    w = (t >= t0) & (t <= t1)
    return np.abs(e[t <= t1]).max(), e[w][-1], t[w][-1]

sidm, cdm = sys.argv[1], sys.argv[2]
t0, t1 = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else (0.5, 5.0)
tS, rc, rS, sS, nS = load(sidm)
tC, _, rC, sC, nC = load(cdm)
print(f'TEST3 core phase {t0}-{t1} Gyr; slope fit 0.1-0.5 kpc; sigma spread 0.1-1 kpc')
print('TEST3   t[Gyr]  slope_SIDM slope_CDM  spread_SIDM spread_CDM')
ok1 = ok2 = True
for i, t in enumerate(tS):
    if t < t0 - 1e-6 or t > t1 + 1e-6: continue
    j = np.argmin(np.abs(tC - t))
    a, b = slope(rc, rS[i], nS[i]), slope(rc, rC[j], nC[j])
    c, d = spread(rc, sS[i]), spread(rc, sC[j])
    ok1 &= a > -0.3; ok2 &= c < 0.1
    print(f'TEST3 {t:7.2f} {a:10.3f} {b:10.3f} {c:12.3f} {d:10.3f}')
emax, elast, tlast = edrift(sidm, t0, t1)
print(f'TEST3 energy: max |dE/E0| for t <= {t1} Gyr = {emax:.2e} (dE/E0 = {elast:+.2e} at {tlast:.2f} Gyr)')
print(f'TEST3 criterion 1 (flat core, slope > -0.3): {"PASS" if ok1 else "FAIL"}')
print(f'TEST3 criterion 2 (isothermal, spread < 0.1): {"PASS" if ok2 else "FAIL"}')
print(f'TEST3 criterion 3 (|dE/E0| < 5e-4): {"PASS" if emax < 5e-4 else "FAIL"}')
