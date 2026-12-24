"""Phase 1 check of the SMX_SIDM_DENSITY smooth pass (no scattering).

Run inside pkdgrav3:  [mpirun -np R] pkdgrav3 [-sz T] check_density.py [outdir]
A periodic box of N=16^3 random particles with Maxwellian velocities is written as tipsy,
loaded, and smoothed with SMX_SIDM_DENSITY (n=32). Checks:
  1. rho equals the built-in SMX_DENSITY result (same kernel and neighbour count),
  2. fBall, rho and the 1D velocity dispersion equal a brute-force numpy calculation (the dispersion is not
     stored: it is recovered from the SIDM time step, fDtSIDM = kappa / (rho sigma/m 4/sqrt(pi) sigma_1D) for
     constant sigma/m without cosmology, which SMX_SIDM_DENSITY computes as the proposals do),
  3. the arrays are saved (sorted by iOrder) so runs with different rank counts can be compared.
"""
import os, sys
import numpy as np
import PKDGRAV as msr
from PKDGRAV import PKD_FIELD, SMOOTH_TYPE
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from sidm_tipsy import write_tipsy_dark

NS = 32
outdir = sys.argv[1] if len(sys.argv) > 1 else '.'
os.makedirs(outdir, exist_ok=True)
rng = np.random.default_rng(12345)
n = 16**3
pos = rng.uniform(-0.5, 0.5, (n, 3)).astype(np.float32)
vel = rng.normal(0.0, 1.0, (n, 3)).astype(np.float32)
mass = np.float32(1.0 / n)
fn = os.path.join(outdir, 'box16.std')
write_tipsy_dark(fn, pos, vel, mass)

KAPPA, SIGMA_M = 0.04, 1.0
time = msr.load(fn, bDoSIDM=True, bPeriodic=True, bEwald=False, bDoGravity=False, nSIDMNeighbors=NS, bDoDensity=True, bMemBall=True,  # density, ball fields
                dSIDMCrossSection=SIGMA_M, dSIDMVelScale=0.0, dSIDMTimestepKappa=KAPPA)
msr.domain_decompose()
msr.build_tree()
msr.smooth(SMOOTH_TYPE.SMOOTH_TYPE_SIDM_DENSITY, n=NS, time=time)
msr.reorder()
rho = msr.get_array(PKD_FIELD.FIELD_DENSITY, time=time).astype(np.float64)
ball = msr.get_array(PKD_FIELD.FIELD_BALL, time=time).astype(np.float64)
sidm = msr.get_array(PKD_FIELD.FIELD_SIDM, time=time)
fdt = sidm[:, 4].astype(np.float64)  # SIDMFIELDS column 4 = fDtSIDM (see PKDGRAV.get_array)
sigv = KAPPA / (rho * SIGMA_M * 4.0 / np.sqrt(np.pi) * fdt)
msr.domain_decompose()
msr.build_tree()
msr.smooth(SMOOTH_TYPE.SMOOTH_TYPE_DENSITY, n=NS, time=time)
msr.reorder()
rho_ref = msr.get_array(PKD_FIELD.FIELD_DENSITY, time=time).astype(np.float64)
np.savez(os.path.join(outdir, 'phase1_arrays.npz'), rho=rho, ball=ball, sigv=sigv, rho_ref=rho_ref)

# Brute force (periodic minimum image), in double, from the float32 inputs actually loaded.
p = pos.astype(np.float64); v = vel.astype(np.float64); m = float(mass)
bf_ball = np.empty(n); bf_rho = np.empty(n); bf_sig = np.empty(n)
for i in range(n):
    d = p - p[i]; d -= np.round(d)
    r2 = np.einsum('ij,ij->i', d, d)
    idx = np.argpartition(r2, NS - 1)[:NS]
    fb = np.sqrt(r2[idx].max())
    q = np.sqrt(r2[idx]) / (0.5 * fb)
    w = np.where(q < 1, 1 - 1.5 * q**2 + 0.75 * q**3, np.where(q < 2, 0.25 * (2 - q)**3, 0.0)) / (np.pi * (0.5 * fb)**3)
    mw = m * w
    vm = (mw[:, None] * v[idx]).sum(0) / mw.sum()
    bf_ball[i] = fb
    bf_rho[i] = mw.sum()
    bf_sig[i] = np.sqrt(max((mw * (v[idx]**2).sum(1)).sum() / mw.sum() - vm @ vm, 0.0) / 3.0)

def rel(a, b): return np.max(np.abs(a - b) / np.abs(b))
res = {'rho vs SMX_DENSITY': rel(rho, rho_ref), 'ball vs brute force': rel(ball, bf_ball),
       'rho vs brute force': rel(rho, bf_rho), 'sigv vs brute force': rel(sigv, bf_sig)}
tol = {'rho vs SMX_DENSITY': 1e-6, 'ball vs brute force': 1e-6, 'rho vs brute force': 1e-5, 'sigv vs brute force': 1e-4}
ok = True
for k, val in res.items():
    flag = val < tol[k]; ok &= flag
    print(f'PHASE1 {k:22s} max rel diff = {val:.3e}  (tol {tol[k]:.0e})  {"PASS" if flag else "FAIL"}')
print(f'PHASE1 mean rho = {rho.mean():.4f} (box mean 1), mean sigv = {sigv.mean():.4f} (input 1)')
print('PHASE1 RESULT', 'PASS' if ok else 'FAIL')
