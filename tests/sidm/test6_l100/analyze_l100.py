"""SIDM Test 6 analysis (L = 100 Mpc/h, 256^3): python analyze_l100.py CDMDIR SIDMDIR [SIDMDIR ...]
Each directory holds a run of l100.pbs (NAME.00100 snapshot at z = 0, NAME.NNNNN.pk, time.log, run.log).
Needs scipy (leap: /user1/shadab/sidm_pkdgrav3/ana/bin/python); 256^3 FoF needs a compute node (~10 GB).
Reports, SIDM relative to CDM:
  1. P(k) ratio at z = 0 at selected k, and max |ratio - 1| for k < 1 h/Mpc (pass: < 1%), and at the
     intermediate outputs (to see when any difference appears),
  2. FoF (b = 0.2) multiplicity function: number of groups per bin of N, ratio SIDM/CDM,
  3. for the NHALO most massive CDM halos (centres refined by shrinking spheres in each snapshot):
     mean ratio of the density in spherical shells (edges 1, 2, 4, ..., 64 softenings), and the 1D
     velocity dispersion within 2 and 8 softenings (SIDM cores are hotter / isothermal),
  4. wall clock, overhead vs CDM, and SIDM statistics from run.log (sub-steps, events, max P).
"""
import os, sys, glob, re
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from sidm_tipsy import read_tipsy_dark
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

L = 100.0                    # Mpc/h
SOFT = 7.8125e-5 * L * 1e3   # comoving softening, kpc/h
NHALO = 20
EDGES = SOFT * 2.0 ** np.arange(0, 7)   # 1 .. 64 softenings
NBINS = 2.0 ** np.arange(5, 20)         # FoF multiplicity bins (particles)

def name_of(d): return os.path.basename(os.path.normpath(d))

def pk_files(d): return sorted(glob.glob(os.path.join(d, f'{name_of(d)}.*.pk')))

def wall(d):
    t = open(os.path.join(d, 'time.log')).read()
    h = re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)', t).group(1).split(':')
    return sum(float(x) * 60**i for i, x in enumerate(reversed(h)))

def sidm_stats(d):
    n = ev = big = 0; pmax = 0.0
    for line in open(os.path.join(d, 'run.log')):
        if line.startswith('SIDM:'):
            w = line.split(); n += 1; ev = int(w[6].rstrip(')')); p = float(w[11])
            pmax = max(pmax, p); big += p > 0.1
    return n, ev, pmax, big

def fof(x, b=0.2):
    n = len(x); ll = b / round(n ** (1 / 3))
    y = np.mod(x + 0.5, 1.0); y[y >= 1.0] = 0.0   # wrap: positions can sit on the box edge
    tree = cKDTree(y, boxsize=1.0); del y
    pairs = tree.query_pairs(ll, output_type='ndarray')
    graph = coo_matrix((np.ones(len(pairs), dtype=np.int8), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    del pairs
    _, lab = connected_components(graph, directed=False)
    return lab, np.bincount(lab)

def centre(x, c, r0):
    r = r0
    for _ in range(60):
        d = x - c; d -= np.round(d)
        s = np.einsum('ij,ij->i', d, d) < r * r
        if s.sum() < 100: break
        c = c + d[s].mean(0); r *= 0.85
    return c

def profile(x, v, m, c):
    """shell masses in EDGES (kpc/h), and 1D velocity dispersion within 2 and 8 softenings"""
    d = x - c; d -= np.round(d)
    r = np.sqrt(np.einsum('ij,ij->i', d, d)) * L * 1e3
    sel = r < EDGES[-1]; r, vv, mm = r[sel], v[sel], m[sel]
    M = np.histogram(r, bins=np.concatenate([[0.0], EDGES]), weights=mm)[0]
    sig = []
    for R in (2 * SOFT, 8 * SOFT):
        s = r < R
        sig.append(np.sqrt(np.mean(np.var(vv[s], axis=0))) if s.sum() > 10 else np.nan)
    return M, np.array(sig)

def load(d):
    _, m, x, v = read_tipsy_dark(os.path.join(d, f'{name_of(d)}.00100'))
    return m, x, v

cdm = sys.argv[1]
pk0 = pk_files(cdm); t0 = wall(cdm)
m0, x0, v0 = load(cdm)
lab0, cnt0 = fof(x0)
order = np.argsort(-cnt0)[:NHALO]
cent = []
for g in order:
    mem = x0[lab0 == g]; ref = mem[0]; dd = mem - ref; dd -= np.round(dd)
    cent.append(centre(x0, ref + dd.mean(0), 0.01))
mult0 = np.histogram(cnt0, bins=NBINS)[0]
prof0 = [profile(x0, v0, m0, c) for c in cent]
del lab0
print(f'TEST6 CDM: wall {t0 / 60:.1f} min; {NHALO} most massive FoF halos N = {cnt0[order].tolist()}')
print(f'TEST6 shells (kpc/h): ' + ', '.join(f'{a:.0f}-{b:.0f}' for a, b in zip(np.concatenate([[0.0], EDGES[:-1]]), EDGES)))
for d in sys.argv[2:]:
    nm = name_of(d); t = wall(d)
    print(f'--- {nm}')
    for f0 in pk0[1:]:
        f = os.path.join(d, os.path.basename(f0).replace(name_of(cdm), nm, 1))
        if not os.path.exists(f): continue
        a0, a = np.loadtxt(f0), np.loadtxt(f)
        sel = (a0[:, 0] < 1.0) & (a0[:, 1] > 0)
        r = a[:, 1] / np.where(a0[:, 1] > 0, a0[:, 1], 1)
        line = f'TEST6 {nm} P(k) {os.path.basename(f0)[-8:-3]}: max|r-1| k<1 = {np.max(np.abs(r[sel] - 1)):.2e}'
        if f0 == pk0[-1]:
            ks = [0.1, 0.5, 1.0, 2.0, 4.0, 7.0]
            line += '; ratio at k = ' + ', '.join(f'{k}: {np.interp(k, a0[:, 0], r):.4f}' for k in ks)
        print(line)
    m, x, v = load(d)
    lab, cnt = fof(x); del lab
    mult = np.histogram(cnt, bins=NBINS)[0]
    print(f'TEST6 {nm} FoF multiplicity N >= ' + ', '.join(f'{int(b)}: {n}/{n0}' for b, n, n0 in zip(NBINS[:-1], mult, mult0) if n0 > 0))
    cs = [centre(x, c, 0.01) for c in cent]
    P = [profile(x, v, m, c) for c in cs]
    off = [np.sqrt(np.sum((lambda d: d - np.round(d))(c1 - c0) ** 2)) * L * 1e3 for c1, c0 in zip(cs, cent)]
    print(f'TEST6 {nm} centre offset SIDM - CDM per halo (kpc/h): ' + ' '.join(f'{o:.0f}' for o in off))
    rho = np.array([np.where(p0[0] > 0, p[0] / np.where(p0[0] > 0, p0[0], 1.0), np.nan) for p, p0 in zip(P, prof0)])
    sig = np.array([p[1] / p0[1] for p, p0 in zip(P, prof0)])
    print(f'TEST6 {nm} shell mass ratio (mean, median over halos): ' + ', '.join(f'{a:.3f}/{b:.3f}' for a, b in zip(np.nanmean(rho, 0), np.nanmedian(rho, 0))))
    print(f'TEST6 {nm} sigma_1D ratio within 2, 8 softenings (mean): {np.nanmean(sig[:, 0]):.3f}, {np.nanmean(sig[:, 1]):.3f}')
    inner = np.array([p[0][:2].sum() / p0[0][:2].sum() for p, p0 in zip(P, prof0)])
    print(f'TEST6 {nm} M(<2 eps) ratio per halo: ' + ' '.join(f'{r:.2f}' for r in inner))
    n, ev, pmax, big = sidm_stats(d)
    print(f'TEST6 {nm}: wall {t / 60:.1f} min, overhead {100 * (t / t0 - 1):+.1f}%; SIDM sub-steps {n}, events {ev}, max P {pmax:.3g}, sub-steps with P > 0.1: {big}')
