"""SIDM Test 2: relaxation of the velocity distribution in a uniform periodic box (no gravity).

Plain Python driver (needs numpy): python test_thermal.py OUTDIR MODE [NGRID] [DT]
pkdgrav3 is started with the command in $PKD_LAUNCH (default "pkdgrav3"), e.g.
    PKD_LAUNCH="mpirun -np 2 /path/pkdgrav3 -sz 8"
The run uses the normal simulation loop (bDoGravity = False), so particles drift between scatters;
without the drift each particle only ever meets the same ~32 neighbours and the relaxation is slower
than the kinetic-theory rate (measured 0.60 instead of 0.80 Gamma in the anisotropy test).

Units: rho = 1, total <v^2> = 3 (sigma_1D = 1), constant sigma/m = sqrt(pi)/4 so that the collision
rate per particle is Gamma = rho sigma/m <|g|> = 1, <|g|> = 4/sqrt(pi) for a Maxwellian.

MODE aniso: Gaussian velocities with <vx^2> = 1 + 2e, <vy^2> = <vz^2> = 1 - e (e = 0.1).
  Isotropic scattering erases the traceless part of g g^T (g = relative velocity) in every collision:
  dA/dt = -1/4 rho (sigma/m) <|g| (gx^2 - (gy^2 + gz^2)/2)>, A = <vx^2> - (<vy^2> + <vz^2>)/2.
  For a near-Maxwellian distribution (linear in e) this gives A(t) = A(0) exp(-lambda t) with
  lambda = 0.8 Gamma (0.808 at e = 0.1 by direct integration over a Gaussian g).
  Pass: lambda fitted over 0 <= t <= 2 within 5% of 0.808. With 48^3 particles the fit scatters by a
  few percent between fit windows (Mac, 9 Dec 2026: 0.794, 0.807, 0.836 for t <= 0.5, 1, 2).
MODE mix: isotropic directions, half the particles at speed 0.5 and half at sqrt(6 - 0.25); run for
  12 collision times. Pass: velocity components consistent with a Gaussian (Kolmogorov-Smirnov
  p > 0.01) and kurtosis within 0.05 of 3.
Both modes: |dE|/E < 1e-6 (float32 velocity storage).
"""
import os, sys, math, glob, shlex, subprocess
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from sidm_tipsy import write_tipsy_dark, read_tipsy_dark

outdir = os.path.abspath(sys.argv[1]); mode = sys.argv[2]
ngrid = int(sys.argv[3]) if len(sys.argv) > 3 else 48
dt = float(sys.argv[4]) if len(sys.argv) > 4 else 0.01
launch = shlex.split(os.environ.get('PKD_LAUNCH', 'pkdgrav3'))
os.makedirs(outdir, exist_ok=True)
n = ngrid**3; m = 1.0 / n
rng = np.random.default_rng(7)
pos = rng.uniform(-0.5, 0.5, (n, 3))
if mode == 'aniso':
    e = 0.1
    vel = rng.normal(0.0, 1.0, (n, 3)) * np.sqrt([1 + 2 * e, 1 - e, 1 - e])
    t_end, nout = 2.0, 20
else:
    u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    vel = u * np.where(np.arange(n) % 2 == 0, 0.5, math.sqrt(6 - 0.25))[:, None]
    t_end, nout = 12.0, 12
nsteps = int(round(t_end / dt))
write_tipsy_dark(os.path.join(outdir, 'ic.std'), pos.astype(np.float32), vel.astype(np.float32), np.float32(m), time=0.0)
with open(os.path.join(outdir, 'run.par'), 'w') as f:
    f.write(f'''achInFile = "ic.std"
achOutName = "snap"
bDoGravity = False
bComove = False
bPeriodic = True
bEwald = False
dDelta = {dt}
nSteps = {nsteps}
iOutInterval = {nsteps // nout}
bDoSIDM = True
dSIDMCrossSection = {math.sqrt(math.pi) / 4}
dSIDMVelScale = 0.0
nSIDMNeighbors = 32
iSIDMSeed = 7
bMemUnordered = False
bNewKDK = True
bOverwrite = True
''')
with open(os.path.join(outdir, 'run.log'), 'w') as log:
    rc = subprocess.call(launch + ['run.par'], cwd=outdir, stdout=log, stderr=subprocess.STDOUT)
if rc != 0:
    print(f'TEST2 pkdgrav3 exit code {rc}; see {outdir}/run.log'); print(f'TEST2 RESULT {mode} FAIL'); sys.exit(1)

def stats(v):
    P = v.T @ v / len(v)
    return P[0, 0] - 0.5 * (P[1, 1] + P[2, 2]), float(np.mean(v**4) / np.mean(v**2)**2), 0.5 * m * (v**2).sum()
ts, A, K, E = [0.0], *[[x] for x in stats(vel.astype(np.float32).astype(np.float64))]
for fn in sorted(glob.glob(os.path.join(outdir, 'snap.[0-9]*'))):
    _, _, _, v = read_tipsy_dark(fn)   # the tipsy header time is 1.0 in non-comoving runs: use the step number
    a, k, en = stats(v); ts.append(int(fn.rsplit('.', 1)[1]) * dt); A.append(a); K.append(k); E.append(en)
ts, A, K, E = map(np.array, (ts, A, K, E))
np.savez(os.path.join(outdir, f'test2_{mode}.npz'), t=ts, aniso=A, kurt=K, E=E)
dE = np.max(np.abs(E - E[0])) / E[0]
checks = []
if mode == 'aniso':
    lam = -np.polyfit(ts, np.log(A), 1)[0]
    checks.append(('relaxation rate', abs(lam / 0.808 - 1) < 0.05, f'lambda = {lam:.4f} Gamma (expected 0.808), A: {A[0]:.4f} -> {A[-1]:.4f} at t = {ts[-1]:g}'))
else:
    _, _, _, v = read_tipsy_dark(sorted(glob.glob(os.path.join(outdir, 'snap.[0-9]*')))[-1])
    x = np.sort(v.ravel()) / math.sqrt(np.mean(v**2))
    cdf = 0.5 * (1 + np.array([math.erf(y / math.sqrt(2)) for y in x]))
    D = np.max(np.maximum(np.arange(1, len(x) + 1) / len(x) - cdf, cdf - np.arange(len(x)) / len(x)))
    ne = len(x) / 3   # conservative: count particles, not components
    lk = (math.sqrt(ne) + 0.12 + 0.11 / math.sqrt(ne)) * D
    p_ks = 2 * sum((-1)**(j - 1) * math.exp(-2 * j * j * lk * lk) for j in range(1, 101))
    checks.append(('Maxwellian (KS)', p_ks > 0.01, f'D = {D:.4f}, p = {p_ks:.3f}'))
    checks.append(('kurtosis', abs(K[-1] - 3) < 0.05, f'kurtosis of v components {K[0]:.3f} -> {K[-1]:.3f} (Gaussian 3)'))
checks.append(('energy', dE < 1e-6, f'max |E(t) - E0|/E0 = {dE:.2e} over {t_end:g} collision times'))
ok = True
print(f'TEST2 mode = {mode}, N = {n}, dt = {dt} (Gamma dt), steps = {nsteps}, launch = {" ".join(launch)}')
for name, flag, msg in checks:
    ok &= bool(flag)
    print(f'TEST2 {name:16s} {"PASS" if flag else "FAIL"}  {msg}')
print(f'TEST2 RESULT {mode}', 'PASS' if ok else 'FAIL')
