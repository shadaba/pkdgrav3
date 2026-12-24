"""SIDM Test 1v: velocity-dependent cross-section sigma/m = s0 / (1 + v^2/w^2)^2 in a uniform periodic box.

Run inside pkdgrav3:  [mpirun -np R] pkdgrav3 [-sz T] test_box_vdep.py OUTDIR W [NGRID] [GAMMA_T] [NSTEPS] [SEED]
Same box as test_box.py (no gravity, no drift, rho = 1, Maxwellian with 1D dispersion 1, code units, so
W is in units of the 1D dispersion; W <= 0 means constant sigma/m). The pair relative speed is Maxwellian
with 1D dispersion sqrt(2). s0 is set so that the mean per-particle rate is
    Gamma = rho <sigma(v) v>_pairs = 1,
with <.> computed by quadrature. The run lasts GAMMA_T (default 0.02, so the second-order change of a
particle's speed by its own scatters is a < 1% effect) in NSTEPS steps (default 10). Checks:
  1. total events: |N_scat - N_exp| < 2 sqrt(N_exp), N_exp = N Gamma t / 2 (tests s0 and the mean of sigma(v) v)
  2. velocity dependence: mean number of scatters per particle, in 12 equal-count bins of the initial
     speed u, against the bin mean of Gamma(u) t, Gamma(u) = rho < sigma(|u - u'|) |u - u'| >_{u' Maxwellian}
     (quadrature over the noncentral-chi relative-speed density). chi^2 over the bins (Poisson errors); pass if the chi^2 p-value > 0.001.
     For constant sigma/m Gamma(u) rises with u; for small W it falls: the two are easily told apart.
  3. momentum and energy: as in Test 1 (< 1e-6).
  4. SIDM time step: fDtSIDM = kappa / (rho_hat <sigma v>(sigma_hat)) with the particle's own kernel density
     and 1D dispersion, <sigma v> the closed form of sidmMeanSigmaV (here by quadrature): pass if the max
     relative difference < 1e-5 (float storage). rho_hat and sigma_hat are not stored: they are recomputed
     here (32 nearest, M4 kernel, periodic) for 20,000 particles from the velocities before the last step,
     those of the last proposals (positions are static; every particle proposes at every step; one pass
     per step, max P_ij << dSIDMMaxPairProb). Printed for information: fDtSIDM Gamma / kappa (Gamma = 1
     is the true mean rate; the 32-neighbour estimates make it noisy and, with smaller W, lower = safer)
     and the same for the old estimate sigma(<v>) <v>; max P_ij is in the SIDM lines.
"""
import os, sys, time as wall
import numpy as np
import PKDGRAV as msr
from PKDGRAV import PKD_FIELD
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from sidm_tipsy import write_tipsy_dark

outdir = sys.argv[1]
W = float(sys.argv[2])
ngrid = int(sys.argv[3]) if len(sys.argv) > 3 else 48
gt = float(sys.argv[4]) if len(sys.argv) > 4 else 0.02
nsteps = int(sys.argv[5]) if len(sys.argv) > 5 else 10
seed = int(sys.argv[6]) if len(sys.argv) > 6 else 2026   # initial conditions; iSIDMSeed = seed - 1984
gdt = gt / nsteps
os.makedirs(outdir, exist_ok=True)
n = ngrid**3

def shape(v): return np.ones_like(v) if W <= 0 else 1.0 / (1.0 + (v / W) ** 2) ** 2

# <sigma(v) v> / s0 over the pair speed distribution (Maxwellian, 1D dispersion sqrt 2)
vq = np.linspace(0.0, 30.0, 300001)
fq = 4 * np.pi * vq**2 * (4 * np.pi) ** -1.5 * np.exp(-vq**2 / 4)
mean_sv = getattr(np, 'trapezoid', getattr(np, 'trapz', None))(shape(vq) * vq * fq, vq)
s0 = 1.0 / mean_sv

rng = np.random.default_rng(seed)
pos = rng.uniform(-0.5, 0.5, (n, 3)).astype(np.float32)
vel = rng.normal(0.0, 1.0, (n, 3)).astype(np.float32)
m = 1.0 / n
fn = os.path.join(outdir, 'box.std')
write_tipsy_dark(fn, pos, vel, np.float32(m))

KAPPA = 0.04
t0 = msr.load(fn, bDoSIDM=True, bPeriodic=True, bEwald=False, bDoGravity=False, bMemUnordered=False,
              dSIDMCrossSection=s0, dSIDMVelScale=W, nSIDMNeighbors=32, dSIDMTimestepKappa=KAPPA, iSIDMSeed=seed - 1984, bVDetails=False)

def state():
    msr.reorder()
    return (msr.get_array(PKD_FIELD.FIELD_VELOCITY, time=t0).astype(np.float64),
            msr.get_array(PKD_FIELD.FIELD_SIDM, time=t0))

v0, _ = state()
P0 = m * v0.sum(0); E0 = 0.5 * m * (v0**2).sum(); norm = m * np.linalg.norm(v0, axis=1).sum()
tw = wall.time()
for k in range(nsteps):
    if k == nsteps - 1:
        v_last, _ = state()  # velocities of the last proposals (check 4)
    msr.domain_decompose()
    msr.build_tree()
    msr.sidm_scatter(time=t0 + k * gdt, delta=gdt)
tw = wall.time() - tw
v1, s1 = state()
nsc = (s1[:, 5].view(np.uint32) >> 12).astype(np.int64)  # SIDMFIELDS column 5 = uFlags, nScatter in bits 12-31 (see PKDGRAV.get_array)
fdt = s1[:, 4].astype(np.float64)              # column 4 = fDtSIDM
dtr = fdt / KAPPA                              # fDtSIDM * Gamma(=1) / kappa
from scipy.spatial import cKDTree
def knn_rho_sigma(idx, vel, k=32):             # rho_hat and sigma_hat (1D) of particles idx, as sidmDensitySigma
    p = pos.astype(np.float64) + 0.5           # in [0, 1): the periodic box of cKDTree
    d, j = cKDTree(p, boxsize=1.0).query(p[idx], k=k)
    h = 0.5 * d[:, -1:]                        # fBall = 2h: distance to the k-th neighbour (the particle is the first)
    q = d / h
    w = np.where(q < 1, 1 - 1.5 * q**2 + 0.75 * q**3, np.where(q < 2, 0.25 * (2 - q)**3, 0.0)) / (np.pi * h**3)
    mw = float(np.float32(m)) * w
    vj = vel.astype(np.float64)[j]
    r = mw.sum(1)
    vm = (mw[:, :, None] * vj).sum(1) / r[:, None]
    return r, np.sqrt(np.maximum((mw * (vj**2).sum(2)).sum(1) / r - (vm**2).sum(1), 0.0) / 3.0)
def mean_sv_of(sig1):                          # <sigma v> for pair speeds of 1D dispersion sqrt(2) sig1
    srel = np.sqrt(2.0) * sig1[:, None]
    x = np.linspace(0.0, 10.0, 4001)[None] * srel
    f = np.sqrt(2 / np.pi) * x**2 / srel**3 * np.exp(-x**2 / (2 * srel**2))
    return trap(s0 * shape(x) * x * f, x, axis=1)
trap = getattr(np, 'trapezoid', getattr(np, 'trapz', None))
sub = np.arange(0, n, max(1, n // 20000))      # 20,000 particles
rho, sig = knn_rho_sigma(sub, v_last)
dt_pred = KAPPA / (rho * mean_sv_of(sig))
dt_rel = np.max(np.abs(fdt[sub] / dt_pred - 1))
vc = 4 / np.sqrt(np.pi) * sig
dtr_old = 1.0 / (rho * s0 * shape(vc) * vc)
N_scat = nsc.sum() / 2
N_exp = 0.5 * n * gt
dP = np.linalg.norm(m * v1.sum(0) - P0) / norm
dE = abs(0.5 * m * (v1**2).sum() - E0) / E0

# per-speed scattered fraction vs prediction (v0 and nsc are both in particle-id order after reorder).
# For a particle of speed u in a Maxwellian bath (1D dispersion 1) the relative speed v = |u - u'| has the
# noncentral-chi(3) density p(v|u) = v / (u sqrt(2 pi)) [exp(-(v-u)^2/2) - exp(-(v+u)^2/2)], so
# Gamma(u) = rho int s0 shape(v) v p(v|u) dv (quadrature). Observable: mean number of scatters per particle,
# expected Gamma(u) t + O((Gamma t)^2) (u changes after a scatter). Not the fraction scattered at least
# once: in a static box (no drift) the neighbour sets and kernel weights never change, so per-particle
# rates are over-dispersed relative to Poisson and that fraction is biased low (seen: -1 to -6% at
# Gamma t = 0.1, larger for smaller W); the mean count is linear in the rates and is not affected.
u = np.linalg.norm(v0, axis=1)
vv = np.linspace(1e-6, 12.0, 24001)
ug = np.linspace(max(u.min(), 1e-4), u.max(), 600)
pv = vv[None] / (ug[:, None] * np.sqrt(2 * np.pi)) * (np.exp(-(vv[None] - ug[:, None]) ** 2 / 2) - np.exp(-(vv[None] + ug[:, None]) ** 2 / 2))
trap = getattr(np, "trapezoid", getattr(np, "trapz", None))
Gg = trap(s0 * shape(vv)[None] * vv[None] * pv, vv, axis=1)
Gu = np.interp(u, ug, Gg)
edges = np.quantile(u, np.linspace(0, 1, 13))
rows, chi2 = [], 0.0
for lo, hi in zip(edges[:-1], edges[1:]):
    s = (u >= lo) & (u < hi) if hi < edges[-1] else (u >= lo)
    k = s.sum()
    pred = Gu[s].mean() * gt; obs = nsc[s].mean()
    err = np.sqrt(pred / k)                              # Poisson error of the mean count
    chi2 += ((obs - pred) / err) ** 2
    rows.append((lo, hi, k, obs, pred, (obs - pred) / err, Gu[s].mean()))
from scipy.stats import chi2 as chi2d
pval = chi2d.sf(chi2, len(rows))
np.savez(os.path.join(outdir, 'test1v.npz'), nscat=nsc, v=v1, rows=np.array(rows))

print(f'TEST1V W = {W}, N = {n}, Gamma t = {gt}, steps = {nsteps}, s0 = {s0:.5f}, <sigma v>/s0 = {mean_sv:.5f}, '
      f'wall = {tw:.1f} s (max P_ij: the SIDM lines)')
print('TEST1V   u_lo   u_hi      n   cnt_obs   cnt_pred   pull   Gamma(u)')
for r in rows:
    print(f'TEST1V {r[0]:6.3f} {r[1]:6.3f} {r[2]:6d}  {r[3]:.5f}   {r[4]:.5f}  {r[5]:+5.2f}  {r[6]:.4f}')
checks = [
    ('scatter count', abs(N_scat - N_exp) < 2 * np.sqrt(N_exp), f'N_scat = {N_scat:.0f}, N_exp = {N_exp:.0f} +- {np.sqrt(N_exp):.0f} ({(N_scat - N_exp) / np.sqrt(N_exp):+.2f} sigma)'),
    ('rate vs speed', pval > 1e-3, f'chi2 = {chi2:.1f} for {len(rows)} bins, p = {pval:.3f}'),
    ('time step', dt_rel < 1e-5, f'max |fDtSIDM / formula - 1| = {dt_rel:.1e}; fDtSIDM Gamma / kappa median {np.median(dtr):.3f} (5-95% {np.quantile(dtr, 0.05):.3f}-{np.quantile(dtr, 0.95):.3f}), old estimate {np.median(dtr_old):.3f}'),
    ('momentum', dP < 1e-6, f'|dP|/sum m|v| = {dP:.2e}'),
    ('energy', dE < 1e-6, f'|dE|/E0 = {dE:.2e}'),
]
ok = True
for name, flag, msg in checks:
    ok &= bool(flag)
    print(f'TEST1V {name:15s} {"PASS" if flag else "FAIL"}  {msg}')
print('TEST1V RESULT', 'PASS' if ok else 'FAIL')
