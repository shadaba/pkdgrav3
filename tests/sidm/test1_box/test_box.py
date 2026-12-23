"""SIDM Test 1: scattering rate and conservation in a uniform periodic box (no gravity, no drift).

Run inside pkdgrav3:  [mpirun -np R] pkdgrav3 [-sz T] test_box.py OUTDIR [NGRID] [NSTEPS] [GAMMA_DT]
N = NGRID^3 equal-mass particles at random positions in a unit periodic box (rho = 1), Maxwellian
velocities with 1D dispersion 1 (mean pair speed <v> = 4/sqrt(pi)), constant sigma/m in code units
chosen so that the per-particle rate is Gamma = rho (sigma/m) <v> = 1. NSTEPS steps of dt = GAMMA_DT
(all particles on rung 0). Expected number of scattering events by t = NSTEPS*dt:
    N_exp = N Gamma t / 2     (each event involves two particles)
The kernel density estimate with the k-th neighbour radius is unbiased for Poisson positions, so
N_exp needs no kernel correction. Checks (all printed with PASS/FAIL):
  1. |N_scat - N_exp| < 2 sqrt(N_exp)
  2. momentum: |sum m v(t) - sum m v(0)| / sum m |v| < 1e-6    (float32 velocity storage)
  3. energy:   |E(t) - E(0)| / E(0) < 1e-6
  4. draws that lapse are rare: |N_draws - N_scat| / N_draws < 1%. Later rounds re-evaluate P_ij with the
     velocities left by earlier scatters (as a serial code would), so a few first-round draws lapse.s
Writes OUTDIR/test1.npz (nScatter and velocities sorted by particle id) to compare rank counts.
"""
import os, sys, time as wall
import numpy as np
import PKDGRAV as msr
from PKDGRAV import PKD_FIELD
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from sidm_tipsy import write_tipsy_dark

outdir = sys.argv[1] if len(sys.argv) > 1 else 'test1'
ngrid = int(sys.argv[2]) if len(sys.argv) > 2 else 32
nsteps = int(sys.argv[3]) if len(sys.argv) > 3 else 500
gdt = float(sys.argv[4]) if len(sys.argv) > 4 else 0.002
os.makedirs(outdir, exist_ok=True)
n = ngrid**3
rng = np.random.default_rng(2026)
pos = rng.uniform(-0.5, 0.5, (n, 3)).astype(np.float32)
vel = rng.normal(0.0, 1.0, (n, 3)).astype(np.float32)
m = 1.0 / n
fn = os.path.join(outdir, 'box.std')
write_tipsy_dark(fn, pos, vel, np.float32(m))
sigma_m = np.sqrt(np.pi) / 4.0   # Gamma = rho * sigma/m * 4/sqrt(pi) = 1

t0 = msr.load(fn, bDoSIDM=True, bPeriodic=True, bEwald=False, bDoGravity=False, bMemUnordered=False,
              dSIDMCrossSection=sigma_m, dSIDMVelScale=0.0, nSIDMNeighbors=32, iSIDMSeed=int(os.environ.get("TEST1_SEED", 42)), bVDetails=False,
              dSIDMMaxPairProb=float(os.environ.get("TEST1_PCAP", 0.1)))

def state():
    msr.reorder()
    v = msr.get_array(PKD_FIELD.FIELD_VELOCITY, time=t0).astype(np.float64)
    s = msr.get_array(PKD_FIELD.FIELD_SIDM, time=t0)
    return v, s

v0, _ = state()
P0 = m * v0.sum(0); E0 = 0.5 * m * (v0**2).sum(); norm = m * np.linalg.norm(v0, axis=1).sum()
tw = wall.time()
for k in range(nsteps):
    msr.domain_decompose()
    msr.build_tree()
    msr.sidm_scatter(time=t0 + k * gdt, delta=gdt)
tw = wall.time() - tw
v1, s1 = state()
nscat_p = s1[:, 7].view(np.uint32).astype(np.int64)
ndraw_p = s1[:, 8].view(np.uint32).astype(np.int64)
pmax = s1[:, 6].max()
N_scat = nscat_p.sum() / 2
N_draw = ndraw_p.sum()
N_exp = 0.5 * n * 1.0 * nsteps * gdt
dP = np.linalg.norm(m * v1.sum(0) - P0) / norm
dE = abs(0.5 * m * (v1**2).sum() - E0) / E0
np.savez(os.path.join(outdir, 'test1.npz'), nscat=nscat_p, v=v1)

checks = [
    ('scatter count', abs(N_scat - N_exp) < 2 * np.sqrt(N_exp), f'N_scat = {N_scat:.0f}, N_exp = {N_exp:.0f} +- {np.sqrt(N_exp):.0f} ({(N_scat - N_exp) / np.sqrt(N_exp):+.2f} sigma)'),
    ('momentum', dP < 1e-6, f'|dP|/sum m|v| = {dP:.2e}'),
    ('energy', dE < 1e-6, f'|dE|/E0 = {dE:.2e}'),
    ('lapsed draws', abs(N_draw - N_scat) < 0.01 * N_draw, f'first-round accepted draws = {N_draw}, scatter events = {N_scat:.0f}'),
]
print(f'TEST1 N = {n}, steps = {nsteps}, Gamma dt = {gdt}, max P_ij = {pmax:.2e}, wall = {tw:.1f} s')
ok = True
for name, flag, msg in checks:
    ok &= bool(flag)
    print(f'TEST1 {name:20s} {"PASS" if flag else "FAIL"}  {msg}')
print('TEST1 RESULT', 'PASS' if ok else 'FAIL')
