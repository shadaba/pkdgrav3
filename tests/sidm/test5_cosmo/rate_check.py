"""SIDM Test 5u: scattering rate in a comoving run against an independent prediction.

python rate_check.py RUNDIR [RUNDIR ...]      (leap: /user1/shadab/sidm_pkdgrav3/ana/bin/python; needs scipy)

RUNDIR is a cosmo.pbs run with a snapshot at every step (EXTRA='iOutInterval = 1'): NAME.NNNNN, run.par,
run.log. Prediction, per snapshot (expected events per unit code time; the sum the code's pair
probabilities add up to):
    R = sum_i sum_{j in NN(i), j != i} 1/2 m sigma(v_ij) v_ij W(r_ij, h_i) / a^3
with the 32 nearest neighbours (self included, as in the code), h_i = r_32 / 2, the M4 kernel, r
comoving (box units), v_ij the physical peculiar relative velocity. Unit conversions are derived here,
independently of pkdgrav3's units.cxx / msr_sidm.cxx, from the code convention G = 1, rho_crit = 1, box = 1
(checked: N m = Omega_m):
    L_u = dBoxSize Mpc/h in cm; rho_crit = 3 H0^2 / (8 pi G); M_u = rho_crit L_u^3; t_u = 1/sqrt(G rho_crit)
    sigma_code = sigma[cm^2/g] M_u / L_u^2;  v_km/s = v_code L_u / t_u / 1e5
    tipsy velocities are written as v_stored / a^2 = dx/dt (comoving), so the peculiar velocity is a v_file.
Measured: events of the SIDM sub-steps whose gravity step label lies in [N, N+1) (an evaluation covers the
interval that follows it: checked with the 'cover' column, the summed SIDM steps). The predicted rate is
integrated over [N, N+1) with the trapezoid rule on the two snapshots, dt = int da / (a H(a)),
H = H0 sqrt(Om a^-3 + OL), H0 = sqrt(8 pi / 3) (code units), a from the snapshot headers.
The instantaneous rate at z > 1 jumps by 20-50% between snapshots (core passages in mergers), so the
comparison is made over blocks of BLOCK steps. PASS per block: |measured / predicted - 1| < 3 sigma_Poisson
+ 5%; and the run's coverage (summed SIDM steps / N) within 1% of the number of steps.
"""
import os, sys, glob, re, math
import numpy as np
from scipy.spatial import cKDTree
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from sidm_tipsy import read_tipsy_dark

G, MPC, KMS = 6.674e-8, 3.0857e24, 1e5
NNB = 32
TRAPZ = getattr(np, "trapezoid", None) or np.trapz

def params(run):
    p = {}
    for l in open(os.path.join(run, 'run.par')):
        l = l.split('#')[0]
        if '=' in l:
            k, v = l.split('=', 1); p[k.strip()] = v.strip().strip('"')
    return p

def log_totals(run):
    """list of (step, cumulative events) at each SIDM sub-step, step from the preceding gravity line"""
    out, step = [], 0.0
    rs = re.compile(r'Calculating Gravity, Step:([0-9.]+).*Redshift:([0-9.eE+-]+)')
    zs = {}
    for l in open(os.path.join(run, 'run.log')):
        m = rs.search(l)
        if m:
            step = float(m.group(1)); zs[step] = float(m.group(2)); continue
        if l.startswith('SIDM: active'):
            out.append((step, int(re.search(r'\(total (\d+)\)', l).group(1))))
    return out, zs

def total_before(tot, s):
    """cumulative count after the last SIDM sub-step with gravity step <= s"""
    c = 0
    for st, t in tot:
        if st <= s + 1e-9: c = t
        else: break
    return c

def a_at(zs, s):
    k = min(zs, key=lambda x: abs(x - s))
    assert abs(k - s) < 1e-6, f'no gravity line at step {s}'
    return 1.0 / (1.0 + zs[k])

def kern(q):
    w = np.where(q < 1, 1 - 1.5 * q**2 + 0.75 * q**3, np.where(q < 2, 0.25 * (2 - q)**3, 0.0))
    return w / np.pi

BLOCK = int(os.environ.get('RATE_BLOCK', '10'))

def predicted(f, sigc, vu, w):
    a, m, x, v = read_tipsy_dark(f)
    mp = float(m[0]); n = len(x)
    xx = np.mod(x + 0.5, 1.0)
    vp = v * a                                                  # peculiar velocity, code units
    tree = cKDTree(xx, boxsize=1.0)
    R = 0.0
    for s in range(0, n, 100000):
        d, j = tree.query(xx[s:s + 100000], k=NNB)
        hb = d[:, -1:] / 2
        W = kern(d / hb) / hb**3
        W[:, 0] = 0.0                                           # self
        dv = np.linalg.norm(vp[s:s + 100000, None, :] - vp[j], axis=2)
        sig = sigc / (1 + (dv * vu / w) ** 2) ** 2 if w > 0 else sigc
        R += 0.5 * mp * np.sum(sig * dv * W) / a**3
    return a, R, n * mp, n

def check(run):
    p = params(run); name = p['achOutName']
    h = float(p['h']); Om = float(p['dOmega0']); OL = float(p['dLambda']); L = float(p['dBoxSize'])
    sig0 = float(p.get('dSIDMCrossSection', 0)); w = float(p.get('dSIDMVelScale', 0))
    H0cgs = 100 * h * KMS / MPC                               # 1/s
    rhoc = 3 * H0cgs**2 / (8 * math.pi * G)
    Lu = L / h * MPC; Mu = rhoc * Lu**3; tu = 1 / math.sqrt(G * rhoc); vu = Lu / tu / KMS
    sigc = sig0 * Mu / Lu**2
    H0c = math.sqrt(8 * math.pi / 3)
    print(f'\nRATE {name}: sigma0 {sig0} cm^2/g, w {w} km/s; v unit {vu:.3f} km/s, M unit {Mu / 1.989e33:.4e} Msun, '
          f'L unit {Lu / 3.0857e21:.1f} kpc; block {BLOCK} steps')
    snaps = {int(f[-5:]): f for f in glob.glob(os.path.join(run, f'{name}.[0-9][0-9][0-9][0-9][0-9]'))}
    pr = {}
    keys = sorted(snaps)
    with Pool(int(os.environ.get('RATE_NPROC', '1'))) as pool:
        out = pool.starmap(predicted, [(snaps[N], sigc, vu, w) for N in keys])
    for N, (a, R, M, n) in zip(keys, out):
        pr[N] = (a, R)
        if N == keys[0]: print(f'RATE {name}: N m = {M:.5f} (Omega_m {Om}), N = {n}'); npart = n
    ev, cov, s = {}, None, 0.0
    rs = re.compile(r'Calculating Gravity, Step:([0-9.]+)')
    for l in open(os.path.join(run, 'run.log')):
        m = rs.search(l)
        if m: s = float(m.group(1)); continue
        if l.startswith('SIDM: active'):
            k = int(math.floor(s + 1e-9)); ev[k] = ev.get(k, 0) + int(l.split()[4])
            if ' cover ' in l: cov = float(l.split(' cover ')[1].split()[0])
    steps = sorted(N for N in pr if N + 1 in pr)
    res = []
    for b0 in range(steps[0], steps[-1] + 1, BLOCK):
        blk = [N for N in steps if b0 <= N < b0 + BLOCK]
        E, P = 0, 0.0
        for N in blk:
            aa = np.linspace(pr[N][0], pr[N + 1][0], 401)
            dtda = 1 / (aa * H0c * np.sqrt(Om * aa**-3 + OL))
            Ra = np.interp(aa, [pr[N][0], pr[N + 1][0]], [pr[N][1], pr[N + 1][1]])
            P += TRAPZ(Ra * dtda, aa); E += ev.get(N, 0)
        if P <= 0: continue
        ratio = E / P; sp = 1 / math.sqrt(max(E, 1)); ok = abs(ratio - 1) < 3 * sp + 0.05
        res.append(ok)
        print(f'RATE {name} steps {blk[0]:3d}-{blk[-1] + 1:3d} z {1 / pr[blk[0]][0] - 1:6.3f}-{1 / pr[blk[-1] + 1][0] - 1:6.3f}: '
              f'events {E} / predicted {P:.1f} = {ratio:.4f} +- {sp:.4f}  {"PASS" if ok else "FAIL"}')
    nsteps = int(p['nSteps'])
    if cov is not None:
        c = cov / npart; okc = abs(c / nsteps - 1) < 0.01
        print(f'RATE {name} coverage: summed SIDM steps / N = {c:.4f} for {nsteps} steps ({c / nsteps - 1:+.2%})  {"PASS" if okc else "FAIL"}')
        res.append(okc)
    return all(res)

if __name__ == '__main__':
    allok = True
    for r in sys.argv[1:]:
        allok &= check(r)
    print('RATE overall', 'PASS' if allok else 'FAIL')
