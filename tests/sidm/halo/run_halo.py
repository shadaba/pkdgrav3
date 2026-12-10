"""Isolated Hernquist halo with SIDM (Tests 3 and 4): write ICs and parameters, run pkdgrav3.

python run_halo.py OUTDIR SIGMA_CM2_PER_G [N] [T_GYR] [NSTEPS] [NOUT] [KAPPA] [ETA]
pkdgrav3 is started with $PKD_LAUNCH (default "pkdgrav3"). Defaults follow the development plan:
N = 1e5, M = 1e10 Msun, a = 2 kpc, softening 50 pc, 10 Gyr. Code units: kpc, 1e10 Msun, G = 1
(time unit 4.715 Myr). SIGMA = 0 runs the CDM control (bDoSIDM off).
Energy conservation is set by the gravity time step: the CDM control (N = 1e4, Mac, 0.5 Gyr) gives
dE/E = -2.5e-3, -5.2e-4, -7.5e-5 for dEta = 0.1, 0.05, 0.025 (bEpsAccStep), hence the default 0.025.
"""
import os, sys, shlex, subprocess, time
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, '..'))
from make_hernquist import sample
from sidm_tipsy import write_tipsy_dark

TIME_UNIT_MYR = 4.7150   # sqrt(kpc^3 / (G 1e10 Msun)) in Myr (units.cxx constants)
outdir = os.path.abspath(sys.argv[1]); sigma = float(sys.argv[2])
N = int(float(sys.argv[3])) if len(sys.argv) > 3 else 100000
t_gyr = float(sys.argv[4]) if len(sys.argv) > 4 else 10.0
nsteps = int(sys.argv[5]) if len(sys.argv) > 5 else 1000
nout = int(sys.argv[6]) if len(sys.argv) > 6 else 40
kappa = float(sys.argv[7]) if len(sys.argv) > 7 else 0.02
eta = float(sys.argv[8]) if len(sys.argv) > 8 else 0.025   # eps/a criterion; CDM control: dE/E = 7.5e-5 per 0.5 Gyr at N = 1e4
launch = shlex.split(os.environ.get('PKD_LAUNCH', 'pkdgrav3'))
os.makedirs(outdir, exist_ok=True)
M, a, rmax = 1.0, 2.0, 100.0
pos, vel = sample(N, M, a, rmax, seed=1)
mtot = M * (rmax * a)**2 / (rmax * a + a)**2
write_tipsy_dark(os.path.join(outdir, 'ic.std'), pos.astype(np.float32), vel.astype(np.float32), np.float32(mtot / N), time=0.0)
dDelta = t_gyr * 1e3 / TIME_UNIT_MYR / nsteps
with open(os.path.join(outdir, 'run.par'), 'w') as f:
    f.write(f'''# Isolated Hernquist halo: N = {N}, M = 1e10 Msun, a = 2 kpc, sigma/m = {sigma} cm^2/g, {t_gyr} Gyr
achInFile = "ic.std"
achOutName = "snap"
bComove = False
bPeriodic = False
bEwald = False
dKpcUnit = 1.0
dMsolUnit = 1e10
dSoft = {os.environ.get('SIDM_SOFT', '0.05')}
dTheta = 0.5
bEpsAccStep = True
dEta = {eta}
dDelta = {dDelta}
nSteps = {nsteps}
iOutInterval = {nsteps // nout}
bMemUnordered = False
bNewKDK = True
bOverwrite = True
bVWarnings = True
bDoSIDM = {sigma > 0}
dSIDMCrossSection = {sigma}
dSIDMTimestepKappa = {kappa}
nSIDMNeighbors = 32
iSIDMSeed = 42
''')
    # extra parameter lines, e.g. SIDM_EXTRA='dSIDMMaxGravSteps = 16' (newline-separated)
    if os.environ.get('SIDM_EXTRA'): f.write(os.environ['SIDM_EXTRA'].replace('\\n', '\n') + '\n')
t0 = time.time()
with open(os.path.join(outdir, 'run.log'), 'w') as log:
    rc = subprocess.call(launch + ['run.par'], cwd=outdir, stdout=log, stderr=subprocess.STDOUT)
print(f'HALO sigma = {sigma} cm^2/g, N = {N}, {t_gyr} Gyr in {nsteps} steps of {dDelta:.4f}: pkdgrav3 exit {rc}, wall {time.time() - t0:.0f} s')
sys.exit(rc)
