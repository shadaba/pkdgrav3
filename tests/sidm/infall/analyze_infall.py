"""SIDM Test 7 analysis: python analyze_infall.py RUNDIR [RUNDIR ...]   (first RUNDIR = reference, e.g. CDM)

Per snapshot (snap.NNNNN, tipsy, particle order = input order) and run, for the primary (P) and the
satellite (S), tracked by their initial member particles (members.npz from run_infall.py):
  centre    shrinking spheres on the members, started at the median position of the object's tracers
            (radius P 30 kpc, S 8 kpc; final sphere 200 particles); time = step x dDelta (run.par)
  velocity  mean velocity of the members within r_v (P: 3 kpc, S: 1 kpc) of the centre
  M_bound   iterative unbinding among the members (10 passes): E = |v - v_c|^2/2 + Phi(r), Phi from the
            spherical bound-mass profile around the centre (no softening; r < 0.05 kpc floored)
  rho_c     bound mass within r_c (P: 2 kpc, S: 0.5 kpc) / volume, 1e7 Msun/kpc^3
  offset    distance between the centre and the mean position of the bound 'stellar' tracers (10% most
            bound members at t = 0), kpc
  d_host    distance from the host centre (shrinking spheres on the host members), kpc
Pair (satellite relative to the primary): separation d_PS, relative speed dv_PS (km/s), and the
satellite's energy in the primary, E_PS = dv^2/2 + Phi_P(d) (Phi_P from the primary's bound members;
E_PS < 0: the satellite is still bound to the primary), and cos of the angle between the host-centric
velocities of P and S (velocity correlation of the pair).
Tracer pair (defined also after the satellite is disrupted): the satellite's 'stellar' tracers (all of them,
bound or not) relative to the primary centre: median separation d_tr, |mean velocity difference| dv_tr (km/s)
and cos of the angle between the host-centric velocities cos_tr. Controls without a host (INFALL_ISO) use
the members' centre of mass in place of the host; quantities of absent objects are nan.
Each run's rows are also saved to RUNDIR/infall_ana.npz (for summarize_infall.py).
Prints a table per run and, at the end, run-vs-reference differences at selected times.
"""
import os, sys, glob
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from sidm_tipsy import read_tipsy_dark

VKMS, TMYR = 207.4, 4.7150
RV = {'primary': 3.0, 'satellite': 1.0}
RC = {'primary': 2.0, 'satellite': 0.5}

def shrink(x, c, r0, nmin=200):
    r = r0
    for _ in range(100):
        d = x - c; s = np.einsum('ij,ij->i', d, d) < r * r
        if s.sum() < nmin: break
        c = x[s].mean(0); r *= 0.9
    return c

def sph_phi(r, m):
    """potential at each r from the spherical distribution of equal masses m at radii r"""
    o = np.argsort(r); rs = np.maximum(r[o], 0.05)
    inner = m * np.arange(1, len(rs) + 1) / rs
    outer = m * (np.cumsum((1 / rs)[::-1])[::-1] - 1 / rs)
    phi = np.empty_like(r); phi[o] = -(inner + outer)
    return phi, o, rs

def unbind(x, v, m, c, rv):
    b = np.ones(len(x), bool)
    for _ in range(10):
        d = np.linalg.norm(x - c, axis=1)
        core = b & (d < rv)
        if core.sum() < 10: core = b
        if not core.any(): return b, v.mean(0)
        vc = v[core].mean(0)
        phi = np.zeros(len(x)); phi[b] = sph_phi(d[b], m)[0]
        e = 0.5 * ((v - vc) ** 2).sum(1) + phi
        nb = b & (e < 0)
        if nb.sum() == b.sum(): break
        b = nb
    return b, vc

def analyse(run):
    mem = np.load(os.path.join(run, 'members.npz'))
    rng = {k: mem[f'range_{k}'] for k in ('host', 'primary', 'satellite')}
    snaps = sorted(f for f in glob.glob(os.path.join(run, 'snap.[0-9][0-9][0-9][0-9][0-9]')))
    par = {l.split('=')[0].strip(): l.split('=')[1].split('#')[0].strip() for l in open(os.path.join(run, 'run.par')) if '=' in l and not l.startswith('#')}
    ddelta = float(par['dDelta'])
    out = []
    cen = {}
    for f in snaps:
        _, m, x, v = read_tipsy_dark(f); mp = m[0]
        row = {'t': int(f[-5:]) * ddelta * TMYR / 1e3}
        h0, h1 = rng['host']
        if h1 > h0:
            cen['host'] = shrink(x[h0:h1], cen.get('host', x[h0:h1].mean(0)), 50.0); vh = v[h0:h1].mean(0)
        else:
            cen['host'] = x.mean(0); vh = v.mean(0)
        res = {}
        for k in ('primary', 'satellite'):
            i0, i1 = rng[k]; xk, vk = x[i0:i1], v[i0:i1]
            if i1 == i0:
                for q in ('M', 'rho', 'off', 'dh'): row[f'{q}_{k}'] = np.nan
                continue
            c0 = np.median(x[mem[f'tracer_{k}']], axis=0)
            c = shrink(xk, c0, 30.0 if k == 'primary' else 8.0); cen[k] = c
            b, vc = unbind(xk, vk, mp, c, RV[k])
            d = np.linalg.norm(xk - c, axis=1)
            trb = mem[f'tracer_{k}'] - i0; trb = trb[b[trb]]
            res[k] = dict(c=c, vc=vc, b=b, d=d)
            row[f'M_{k}'] = b.sum() * mp * 1e10
            row[f'rho_{k}'] = (b & (d < RC[k])).sum() * mp * 1e10 / (4 / 3 * np.pi * RC[k] ** 3) / 1e7
            row[f'off_{k}'] = np.linalg.norm(x[i0:i1][trb].mean(0) - c) if len(trb) else np.nan
            row[f'dh_{k}'] = np.linalg.norm(c - cen['host'])
        for q in ('d_PS', 'dv_PS', 'E_PS', 'cos_v', 'd_tr', 'dv_tr', 'cos_tr'): row[q] = np.nan
        if len(res) < 2:
            out.append(row); continue
        P, S = res['primary'], res['satellite']
        st = mem['tracer_satellite']
        row['d_tr'] = np.median(np.linalg.norm(x[st] - P['c'], axis=1))
        a, bb = P['vc'] - vh, v[st].mean(0) - vh
        row['dv_tr'] = np.linalg.norm(bb - a) * VKMS
        row['cos_tr'] = a @ bb / (np.linalg.norm(a) * np.linalg.norm(bb))
        dr = S['c'] - P['c']; dv = S['vc'] - P['vc']; dps = np.linalg.norm(dr)
        i0, i1 = rng['primary']
        rp = np.linalg.norm(x[i0:i1][P['b']] - P['c'], axis=1)
        mpin = (rp < dps).sum() * mp; mpout = mp * np.sum(1 / rp[rp >= dps])
        row['d_PS'] = dps; row['dv_PS'] = np.linalg.norm(dv) * VKMS
        row['E_PS'] = (0.5 * dv @ dv - mpin / dps - mpout) * VKMS ** 2
        a, bb = P['vc'] - vh, S['vc'] - vh
        row['cos_v'] = a @ bb / (np.linalg.norm(a) * np.linalg.norm(bb))
        out.append(row)
    return out

COLS = [('t', '{:5.2f}'), ('dh_primary', '{:6.1f}'), ('dh_satellite', '{:6.1f}'), ('M_primary', '{:9.3e}'),
        ('M_satellite', '{:9.3e}'), ('rho_primary', '{:7.3f}'), ('rho_satellite', '{:7.3f}'),
        ('off_primary', '{:6.2f}'), ('off_satellite', '{:6.2f}'), ('d_PS', '{:6.1f}'), ('dv_PS', '{:6.1f}'),
        ('E_PS', '{:+8.0f}'), ('cos_v', '{:+6.3f}'), ('d_tr', '{:6.1f}'), ('dv_tr', '{:6.1f}'), ('cos_tr', '{:+6.3f}')]
res = {}
for run in sys.argv[1:]:
    name = os.path.basename(os.path.normpath(run)); res[name] = analyse(run)
    np.savez(os.path.join(run, 'infall_ana.npz'), **{k: np.array([r[k] for r in res[name]]) for k in res[name][0]})
    print(f'\nINFALL {name}: d_host (kpc) P S | M_bound (Msun) P S | rho_c (1e7 Msun/kpc^3) P (<2 kpc) S (<0.5 kpc) | '
          f'tracer offset (kpc) P S | d_PS (kpc) dv_PS (km/s) E_PS (km^2/s^2) cos(v_P, v_S) | d_tr dv_tr cos_tr')
    for r in res[name]:
        print('INFALL ' + ' '.join(fmt.format(r[k]) for k, fmt in COLS))
names = list(res)
if len(names) > 1:
    ref = res[names[0]]
    print(f'\nINFALL ratios / differences relative to {names[0]} (every 4th snapshot)')
    for n in names[1:]:
        for a, b in list(zip(ref, res[n]))[::4]:
            print(f'INFALL {n:10s} t {b["t"]:5.2f}  M_P {b["M_primary"] / a["M_primary"]:.3f}  M_S {b["M_satellite"] / max(a["M_satellite"], 1):.3f}  '
                  f'rho_P {b["rho_primary"] / a["rho_primary"]:.3f}  rho_S {b["rho_satellite"] / max(a["rho_satellite"], 1e-9):.3f}  '
                  f'd_host P {b["dh_primary"] - a["dh_primary"]:+6.1f} S {b["dh_satellite"] - a["dh_satellite"]:+6.1f}  '
                  f'd_PS {b["d_PS"] - a["d_PS"]:+6.1f}  dv_PS {b["dv_PS"] - a["dv_PS"]:+6.1f}  '
                  f'off_S {b["off_satellite"]:.2f} vs {a["off_satellite"]:.2f}')
