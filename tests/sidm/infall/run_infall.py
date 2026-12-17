"""SIDM Test 7: a bound pair (LMC-like primary + its satellite) falling into a Milky Way-like host.

python run_infall.py OUTDIR MODEL [MP_MSUN] [T_GYR] [NSTEPS] [NOUT] [ETA]
MODEL: cdm | s1 (constant sigma/m = 1 cm^2/g) | vd (sigma/m = 70 / (1 + v^2/w^2)^2 cm^2/g, w = 40 km/s)
       | sX (constant X cm^2/g) | vdS0:W (sigma0 S0, w W km/s).
Code units: kpc, 1e10 Msun, G = 1 (velocity 207.4 km/s, time 4.715 Myr). Equal-mass particles of MP_MSUN
(default 5e5). pkdgrav3 is started with $PKD_LAUNCH; extra parameter lines from $SIDM_EXTRA.

Objects (Hernquist, isotropic equilibrium DFs from ../halo/make_hernquist.py, truncated):
  host     M = 1e12, a = 30 kpc, cut at 10 a        (sigma_1D ~ 100-150 km/s)
  primary  M = 1e11, a = 6 kpc,  cut at 6 a = 36 kpc (inside its Hill radius at 100 kpc, ~38 kpc)
  satellite M = 1e10, a = 2 kpc, cut at 4.5 a = 9 kpc (the Test 3 halo; Hill radius in the primary at 25 kpc ~9 kpc)
Orbits: the primary starts at the apocentre 100 kpc of a host orbit with pericentre 30 kpc (point-mass
primary in the untruncated host potential); the satellite on a circular orbit of radius 25 kpc around
the primary (enclosed primary mass), inclined 60 degrees to the infall plane. Total momentum is zero.
For the velocity-dependent model sigma/m at typical pair speeds: satellite centre (~2 x 30 km/s) a few
cm^2/g, primary-satellite (~110 km/s) ~1, host-primary (~250 km/s) < 0.1 (printed).
Writes OUTDIR/ic.std (particle order host, primary, satellite), OUTDIR/members.npz (index ranges, and for
the primary and the satellite the 10% most bound particles at t = 0: the 'stellar' tracer), run.par.
"""
import os, sys, shlex, subprocess, time, math
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'halo')); sys.path.insert(0, os.path.join(here, '..'))
from make_hernquist import sample
from sidm_tipsy import write_tipsy_dark

VKMS, TMYR = 207.4, 4.7150
outdir = os.path.abspath(sys.argv[1]); model = sys.argv[2]
mp = float(sys.argv[3]) / 1e10 if len(sys.argv) > 3 else 5e-5
t_gyr = float(sys.argv[4]) if len(sys.argv) > 4 else 4.0
nsteps = int(sys.argv[5]) if len(sys.argv) > 5 else 400
nout = int(sys.argv[6]) if len(sys.argv) > 6 else 80
eta = float(sys.argv[7]) if len(sys.argv) > 7 else 0.025
launch = shlex.split(os.environ.get('PKD_LAUNCH', 'pkdgrav3'))
if model == 'cdm': sig0, w = 0.0, 0.0
elif model == 's1': sig0, w = 1.0, 0.0
elif model == 'vd': sig0, w = 70.0, 40.0
elif model.startswith('vd'): sig0, w = map(float, model[2:].split(':'))
elif model.startswith('s'): sig0, w = float(model[1:]), 0.0
else: sys.exit(f'unknown model {model}')

OBJ = [('host', 100.0, 30.0, 10.0, 1), ('primary', 10.0, 6.0, 6.0, 2), ('satellite', 1.0, 2.0, 4.5, 3)]
def mtrunc(M, a, c): return M * c * c / (c + 1) ** 2
def menc(M, a, r): return M * r * r / (r + a) ** 2

parts, ranges, n0 = [], {}, 0
for name, M, a, c, seed in OBJ:
    N = int(round(mtrunc(M, a, c) / mp))
    p, v = sample(N, M, a, c, seed)
    parts.append([p, v, M, a]); ranges[name] = (n0, n0 + N); n0 += N

# host orbit of the primary: apocentre ra, pericentre rp in Phi = -M/(r+a)
Mh, ah = 100.0, 30.0
ra, rp = 100.0, 30.0
phi = lambda r: -Mh / (r + ah)
vt = math.sqrt(2 * (phi(ra) - phi(rp)) / (ra**2 / rp**2 - 1))
# satellite: circular at 20 kpc around the primary, orbit plane inclined 60 deg
ds = 25.0; vs = math.sqrt(menc(10.0, 6.0, ds) / ds); inc = math.radians(60)
xp, vp = np.array([ra, 0, 0]), np.array([0, vt, 0])
xs_rel = ds * np.array([1.0, 0, 0])
vs_rel = vs * np.array([0, math.cos(inc), math.sin(inc)])
mP = len(parts[1][0]) * mp; mS = len(parts[2][0]) * mp
# primary + satellite as a pair about their centre of mass placed on the host orbit
cm = (mS * xs_rel) / (mP + mS); cv = (mS * vs_rel) / (mP + mS)
parts[1][0] += xp - cm; parts[1][1] += vp - cv
parts[2][0] += xp - cm + xs_rel; parts[2][1] += vp - cv + vs_rel
pos = np.concatenate([q[0] for q in parts]); vel = np.concatenate([q[1] for q in parts])
vel -= vel.mean(0); pos -= pos.mean(0)          # equal masses: zero total momentum, CM at the origin

# 'stellar' tracers: 10% most bound members of primary and satellite at t = 0 (own Hernquist potential)
tr = {}
for name, (M, a) in (('primary', parts[1][2:]), ('satellite', parts[2][2:])):
    i0, i1 = ranges[name]; x = pos[i0:i1]; v = vel[i0:i1]
    c = x.mean(0); u = v.mean(0)
    e = 0.5 * ((v - u) ** 2).sum(1) - M / (np.linalg.norm(x - c, axis=1) + a)
    tr[name] = i0 + np.argsort(e)[: (i1 - i0) // 10]
os.makedirs(outdir, exist_ok=True)
np.savez(os.path.join(outdir, 'members.npz'), **{f'range_{k}': np.array(v) for k, v in ranges.items()},
         **{f'tracer_{k}': v for k, v in tr.items()}, mp=mp)
write_tipsy_dark(os.path.join(outdir, 'ic.std'), pos.astype(np.float32), vel.astype(np.float32), np.float32(mp), time=0.0)

def sig(v): return sig0 if w <= 0 else sig0 / (1 + (v / w) ** 2) ** 2
T_orb = 2 * math.pi * ra / (math.sqrt(menc(Mh, ah, ra) / ra) * VKMS) * 0.9778
print(f'INFALL model {model}: sigma0 {sig0} cm^2/g, w {w} km/s; sigma/m at 60 / 110 / 250 km/s = '
      f'{sig(60):.3g} / {sig(110):.3g} / {sig(250):.3g}')
print(f'INFALL N = {len(pos)} (host {ranges["host"][1]}, primary {ranges["primary"][1] - ranges["primary"][0]}, '
      f'satellite {ranges["satellite"][1] - ranges["satellite"][0]}), mp = {mp * 1e10:.3g} Msun; '
      f'primary v_t = {vt * VKMS:.1f} km/s at {ra} kpc (pericentre {rp}); satellite v_c = {vs * VKMS:.1f} km/s at {ds} kpc; '
      f'circular period at {ra} kpc {T_orb:.2f} Gyr')

dDelta = t_gyr * 1e3 / TMYR / nsteps
with open(os.path.join(outdir, 'run.par'), 'w') as f:
    f.write(f'''# Test 7 infall: model {model}, sigma0 {sig0} cm^2/g, w {w} km/s, {t_gyr} Gyr
achInFile = "ic.std"
achOutName = "snap"
bComove = False
bPeriodic = False
bEwald = False
dKpcUnit = 1.0
dMsolUnit = 1e10
dSoft = {os.environ.get('SIDM_SOFT', '0.1')}
dTheta = 0.5
bEpsAccStep = True
dEta = {eta}
dDelta = {dDelta}
nSteps = {nsteps}
iOutInterval = {max(1, nsteps // nout)}
bMemUnordered = False
bNewKDK = True
bOverwrite = True
bVWarnings = True
bDoSIDM = {sig0 > 0}
dSIDMCrossSection = {sig0}
dSIDMVelScale = {w}
dSIDMTimestepKappa = 0.04
dSIDMMaxGravSteps = 16
nSIDMNeighbors = 32
iSIDMSeed = 42
''')
    if os.environ.get('SIDM_EXTRA'): f.write(os.environ['SIDM_EXTRA'].replace('\\n', '\n') + '\n')
if os.environ.get('INFALL_IC_ONLY'): sys.exit(0)
t0 = time.time()
with open(os.path.join(outdir, 'run.log'), 'w') as log:
    rc = subprocess.call(launch + ['run.par'], cwd=outdir, stdout=log, stderr=subprocess.STDOUT)
print(f'INFALL pkdgrav3 exit {rc}, wall {time.time() - t0:.0f} s')
sys.exit(rc)
