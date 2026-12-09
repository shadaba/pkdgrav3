"""SIDM Test 5 analysis: python analyze_cosmo.py CDMDIR SIDMDIR [SIDMDIR ...]
Each directory holds a run of cosmo.pbs (NAME.00100 snapshot at z = 0, NAME.NNNNN.pk, NAME.00100.fofstats.0,
time.log). Reports
  1. P(k) ratio SIDM/CDM at z = 0 for k < 1 h/Mpc (pass: max |ratio - 1| < 1%),
  2. stacked density profiles of the 10 most massive FoF halos (centres refined by shrinking spheres),
     and the ratio SIDM/CDM of the mass within 2, 4 and 8 comoving softening lengths,
  3. wall-clock overhead relative to CDM (pass for sigma/m = 1: <= 25%).
"""
import os, sys, glob, re
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from sidm_tipsy import read_tipsy_dark

L = 12.5                     # Mpc/h
SOFT = 1.5625e-4 * L * 1e3   # comoving softening in kpc/h
GROUP = np.dtype([('rPot', '<f4', 3), ('minPot', '<f4'), ('rcen', '<f4', 3), ('rcom', '<f4', 3), ('vcom', '<f4', 3),
                  ('angular', '<f4', 3), ('inertia', '<f4', 6), ('sigma', '<f4'), ('rMax', '<f4'), ('fMass', '<f4'),
                  ('env0', '<f4'), ('env1', '<f4'), ('rHalf', '<f4'), ('nBH', '<i4'), ('nStar', '<i4'), ('nGas', '<i4'),
                  ('nDM', '<i4'), ('gid', '<u8')])
assert GROUP.itemsize == 136

def name_of(d): return os.path.basename(os.path.normpath(d))

def pk(d):
    fn = sorted(glob.glob(os.path.join(d, f'{name_of(d)}.*.pk')))[-1]
    a = np.loadtxt(fn)
    return a[:, 0], a[:, 1], fn

def wall(d):
    t = open(os.path.join(d, 'time.log')).read()
    h = re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)', t).group(1).split(':')
    return sum(float(x) * 60**i for i, x in enumerate(reversed(h)))

def halos(d, nhalo=10):
    g = np.fromfile(sorted(glob.glob(os.path.join(d, '*.00100.fofstats.0')))[-1], dtype=GROUP)
    g = g[np.argsort(-g['fMass'])][:nhalo]
    _, m, x, _ = read_tipsy_dark(os.path.join(d, f'{name_of(d)}.00100'))
    return g, m, x

def centre(x, c, r0):
    r = r0
    for _ in range(40):
        d = x - c; d -= np.round(d)
        s = np.einsum('ij,ij->i', d, d) < r * r
        if s.sum() < 100: break
        c = c + d[s].mean(0); r *= 0.85
    return c

def enclosed(x, m, c, radii):
    d = x - c; d -= np.round(d)
    r = np.sqrt(np.einsum('ij,ij->i', d, d)) * L * 1e3   # kpc/h comoving
    return np.array([m[r < R].sum() for R in radii])

cdm = sys.argv[1]
k0, p0, f0 = pk(cdm); t0 = wall(cdm)
g0, m0, x0 = halos(cdm)
radii = SOFT * np.array([2.0, 4.0, 8.0])
cent = [centre(x0, gg['rcen'].astype(np.float64), 0.2 * gg['rMax'] + 1e-3) for gg in g0]
M0 = np.array([enclosed(x0, m0, c, radii) for c in cent])
print(f'TEST5 CDM: {f0}, wall {t0 / 60:.1f} min, 10 most massive halos: N = {np.sort(g0["nDM"])[::-1]}')
for d in sys.argv[2:]:
    k, p, f = pk(d); t = wall(d)
    assert np.allclose(k, k0)
    sel = (k < 1.0) & (p0 > 0)
    dev = np.max(np.abs(p[sel] / p0[sel] - 1))
    _, m, x = halos(d)
    # match the CDM halos: the same initial conditions, so use the CDM centres refined in the SIDM snapshot
    M = np.array([enclosed(x, m, centre(x, c, 0.05), radii) for c in cent])
    ratio = (M / M0).mean(0)
    over = t / t0 - 1
    print(f'TEST5 {name_of(d)}: P(k) max |SIDM/CDM - 1| for k < 1 h/Mpc = {dev:.2e} ({"PASS" if dev < 0.01 else "FAIL"})')
    print(f'TEST5 {name_of(d)}: mean M(<r) SIDM/CDM over the 10 halos at r = 2, 4, 8 softenings ({radii[0]:.1f}, {radii[1]:.1f}, {radii[2]:.1f} kpc/h): '
          + ', '.join(f'{x:.3f}' for x in ratio))
    print(f'TEST5 {name_of(d)}: wall {t / 60:.1f} min, overhead {100 * over:+.1f}%' + (f' ({"PASS" if over <= 0.25 else "FAIL"} for sigma/m = 1)' if name_of(d) == 's1' else ''))
