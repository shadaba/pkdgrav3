"""First look at group-scale splashback, CDM vs SIDM (Test 6 runs, L = 100 Mpc/h, 256^3, z = 0).
Usage: python splashback_l100.py CDMDIR SIDMDIR [SIDMDIR ...]   (leap: ana venv, on a compute node)

Method
  * Haloes: FoF (b = 0.2) on the CDM snapshot only. Centre: shrinking spheres from the FoF centre of mass
    (down to 100 particles). M200m, R200m: largest radius with mean enclosed density >= 200 rho_mean.
  * Sample: CDM M200m in mass bins (Msun/h) [1e13, 3e13), [3e13, 1e14), [1e14, inf); same haloes in every
    run (paired). SIDM centre: shrinking spheres started at the CDM centre with radius R200m (CDM).
  * Environment: overdensity delta_env of the shell 4-8 Mpc/h around the CDM centre (outside 2 R200m for
    every halo here); within each mass bin the haloes are split at the median delta_env.
  * Profile: rho(r)/rho_mean in 32 log bins of r/R200m(CDM) between 0.1 and 8, stacked as the mean
    over haloes (the same R200m(CDM) scaling in both runs, so the SIDM profile change is not mixed with
    a change of R200m). Log slope: Savitzky-Golay (window 7, order 3) on ln rho vs ln r.
    r_sp: minimum of the slope in 0.5-3 R200m, refined by a parabola through the 3 lowest points.
  * Errors: 200 bootstrap resamples of the haloes, the same resample for CDM and SIDM, so Delta r_sp
    and the profile ratio errors are paired (cosmic variance largely cancels).
"""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from sidm_tipsy import read_tipsy_dark
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.signal import savgol_filter

L, OM = 100.0, 0.32
NP = 256 ** 3
MP = OM * 2.775e11 * L ** 3 / NP        # particle mass, Msun/h
NBAR = float(NP)                          # particles per unit (box) volume
MBINS = [(1e13, 3e13), (3e13, 1e14), (1e14, np.inf)]
XB = np.logspace(np.log10(0.1), np.log10(8.0), 33); XC = np.sqrt(XB[1:] * XB[:-1])
ENV = (4.0 / L, 8.0 / L)
NBOOT = 200
rng = np.random.default_rng(1)

def name_of(d): return os.path.basename(os.path.normpath(d))

def load(d):
    _, _, x, _ = read_tipsy_dark(os.path.join(d, f'{name_of(d)}.00100'))
    y = np.mod(x + 0.5, 1.0); y[y >= 1.0] = 0.0
    return y

def fof(y, tree, b=0.2):
    pairs = tree.query_pairs(b / round(len(y) ** (1 / 3)), output_type='ndarray')
    g = coo_matrix((np.ones(len(pairs), dtype=np.int8), (pairs[:, 0], pairs[:, 1])), shape=(len(y), len(y)))
    del pairs
    return connected_components(g, directed=False)[1]

def dist(y, c):
    d = y - c; d -= np.round(d); return np.sqrt(np.einsum('ij,ij->i', d, d))

def shrink(y, tree, c, r0):
    idx = np.array(tree.query_ball_point(c, r0)); p = y[idx]; r = r0
    for _ in range(80):
        d = p - c; d -= np.round(d)
        s = np.einsum('ij,ij->i', d, d) < r * r
        if s.sum() < 100: break
        c = np.mod(c + d[s].mean(0), 1.0); r *= 0.9
    return c

def r200m(y, tree, c, rmax):
    r = np.sort(dist(y[tree.query_ball_point(c, rmax)], c))
    n = np.arange(1, len(r) + 1)
    ok = np.nonzero(n >= 200 * NBAR * 4 / 3 * np.pi * r ** 3)[0]
    return (r[ok[-1]], ok[-1] + 1) if len(ok) else (np.nan, 0)

def counts(y, tree, c, R):
    r = dist(y[tree.query_ball_point(c, XB[-1] * R)], c) / R
    return np.histogram(r, bins=XB)[0]

def rsp(prof):
    """prof: mean rho/rho_mean in XB bins -> (r_sp/R200m, slope at r_sp, slope array)"""
    lg = savgol_filter(np.log(np.maximum(prof, 1e-30)), 7, 3)
    s = np.gradient(lg, np.log(XC))
    w = np.nonzero((XC > 0.5) & (XC < 3.0))[0]; i = w[np.argmin(s[w])]
    if 0 < i < len(s) - 1:
        a, b, _ = np.polyfit(np.log(XC[i - 1:i + 2]), s[i - 1:i + 2], 2)
        x = -b / (2 * a) if a > 0 else np.log(XC[i])
        x = np.clip(x, np.log(XC[i - 1]), np.log(XC[i + 1]))
    else: x = np.log(XC[i])
    return np.exp(x), s[i], s

t0 = time.time()
cdm, sidms = sys.argv[1], sys.argv[2:]
y = load(cdm); tree = cKDTree(y, boxsize=1.0)
lab = fof(y, tree); cnt = np.bincount(lab)
big = np.nonzero(cnt >= int(0.5e13 / MP))[0]
print(f'particle mass {MP:.3e} Msun/h; FoF groups with N >= {int(0.5e13 / MP)}: {len(big)}  ({time.time() - t0:.0f} s)')
order = np.argsort(lab); starts = np.searchsorted(lab[order], big)
cen, R, M, env = [], [], [], []
for g, s0 in zip(big, starts):
    mem = y[order[s0:s0 + cnt[g]]]; d = mem - mem[0]; d -= np.round(d)
    c = np.mod(mem[0] + d.mean(0), 1.0)
    rest = (cnt[g] / (200 * NBAR * 4 / 3 * np.pi)) ** (1 / 3)
    c = shrink(y, tree, c, 1.5 * rest)
    r, n = r200m(y, tree, c, 3 * rest)
    ne = tree.query_ball_point(c, ENV[1], return_length=True) - tree.query_ball_point(c, ENV[0], return_length=True)
    cen.append(c); R.append(r); M.append(n * MP)
    env.append(ne / (NBAR * 4 / 3 * np.pi * (ENV[1] ** 3 - ENV[0] ** 3)) - 1)
del lab, order
cen, R, M, env = map(np.array, (cen, R, M, env))
keep = M >= MBINS[0][0]; cen, R, M, env = cen[keep], R[keep], M[keep], env[keep]
print(f'haloes with M200m >= 1e13: {len(M)}; R200m (Mpc/h) {R.min() * L:.2f}-{R.max() * L:.2f}  ({time.time() - t0:.0f} s)')
vol = 4 / 3 * np.pi * (XB[1:] ** 3 - XB[:-1] ** 3)
P = {'cdm': np.array([counts(y, tree, c, r) for c, r in zip(cen, R)]) / (NBAR * vol[None] * R[:, None] ** 3)}
Ms = {}
for d in sidms:
    del tree, y; y = load(d); tree = cKDTree(y, boxsize=1.0)
    cs = np.array([shrink(y, tree, c, r) for c, r in zip(cen, R)])
    Ms[name_of(d)] = np.array([r200m(y, tree, c, 3 * r)[1] for c, r in zip(cs, R)]) * MP
    off = np.array([dist(a[None], b)[0] for a, b in zip(cs, cen)]) / R
    print(f'{name_of(d)}: SIDM-CDM centre offset / R200m median {np.median(off):.3f}, > 0.1 for {np.sum(off > 0.1)}; '
          f'M200m ratio median {np.median(Ms[name_of(d)] / M):.4f}  ({time.time() - t0:.0f} s)')
    P[name_of(d)] = np.array([counts(y, tree, c, r) for c, r in zip(cs, R)]) / (NBAR * vol[None] * R[:, None] ** 3)
np.savez('splashback_l100.npz', XB=XB, M=M, R=R, env=env, **{f'P_{k}': v for k, v in P.items()},
         **{f'M_{k}': v for k, v in Ms.items()})

def report(sel, label):
    n = sel.sum()
    if n < 10: print(f'\n{label}: {n} haloes, skipped'); return
    ix = np.nonzero(sel)[0]
    boots = [rng.choice(ix, len(ix)) for _ in range(NBOOT)]
    base = rsp(P['cdm'][ix].mean(0)); bc = np.array([rsp(P['cdm'][b].mean(0))[0] for b in boots])
    print(f'\n{label}: {n} haloes, median M200m {np.median(M[ix]):.2e}, median delta_env {np.median(env[ix]):+.2f}')
    print(f'  cdm      r_sp/R200m {base[0]:.3f} +- {bc.std():.3f}  min slope {base[1]:.2f}')
    for k in Ms:
        s = rsp(P[k][ix].mean(0)); bs = np.array([rsp(P[k][b].mean(0))[0] for b in boots])
        print(f'  {k:8s} r_sp/R200m {s[0]:.3f} +- {bs.std():.3f}  min slope {s[1]:.2f}  '
              f'Delta r_sp/r_sp(cdm) {s[0] / base[0] - 1:+.4f} +- {(bs / bc - 1).std():.4f} (paired)')
        rat = P[k][ix].mean(0) / P['cdm'][ix].mean(0)
        rb = np.array([P[k][b].mean(0) / P['cdm'][b].mean(0) for b in boots]).std(0)
        sel_r = [np.argmin(abs(XC - x)) for x in (0.12, 0.2, 0.3, 0.5, 0.8, 1.0, 1.3, 1.6, 2.0, 3.0, 5.0)]
        print('    rho ratio at r/R200m ' + ' '.join(f'{XC[i]:.2f}:{rat[i]:.3f}({rb[i]:.3f})' for i in sel_r))
    print('    slope cdm   ' + ' '.join(f'{x:.2f}:{v:+.2f}' for x, v in zip(XC[8:28:2], base[2][8:28:2])))
    for k in Ms:
        s = rsp(P[k][ix].mean(0))[2]
        print(f'    slope {k:5s} ' + ' '.join(f'{x:.2f}:{v:+.2f}' for x, v in zip(XC[8:28:2], s[8:28:2])))

for lo, hi in MBINS:
    sel = (M >= lo) & (M < hi)
    report(sel, f'M200m [{lo:.0e}, {hi:.0e})')
    if sel.sum() >= 20:
        med = np.median(env[sel])
        report(sel & (env < med), f'M200m [{lo:.0e}, {hi:.0e}) low delta_env (< {med:+.2f})')
        report(sel & (env >= med), f'M200m [{lo:.0e}, {hi:.0e}) high delta_env (>= {med:+.2f})')
print(f'\ntotal {time.time() - t0:.0f} s')
