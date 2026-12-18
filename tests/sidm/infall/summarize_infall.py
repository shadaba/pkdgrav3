"""SIDM Test 7 follow-up: mean and scatter over realisations, per model.

python summarize_infall.py MODEL=RUN[,RUN...] [MODEL=RUN,...] ...     (reads RUN/infall_ana.npz)

Per run:
  t_dis   first time the satellite's bound mass falls below 1% of its value in the first snapshot (Gyr)
  t_unb   first time the satellite is no longer bound to the primary (E_PS > 0, or satellite disrupted)
Per model (mean +- standard deviation over the runs; with n runs, the error of the mean is sd / sqrt(n)):
  t_dis, t_unb, and at the times listed in TIMES: satellite and primary bound mass, satellite central
  density, tracer offset, and the tracer-pair kinematics d_tr, dv_tr, cos_tr.
"""
import os, sys
import numpy as np

TIMES = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]
Q = [('M_satellite', 1e9, 'M_S/1e9'), ('M_primary', 1e10, 'M_P/1e10'), ('rho_satellite', 1, 'rho_S'),
     ('off_satellite', 1, 'off_S'), ('d_tr', 1, 'd_tr'), ('dv_tr', 1, 'dv_tr'), ('cos_tr', 1, 'cos_tr')]

def times_of(d):
    t = d['t']; ms = d['M_satellite']; m0 = ms[0]
    dis = np.nonzero(ms < 0.01 * m0)[0]
    t_dis = t[dis[0]] if len(dis) else np.nan
    unb = np.nonzero((d['E_PS'] > 0) | (ms < 0.01 * m0) | ~np.isfinite(d['E_PS']))[0]
    t_unb = t[unb[0]] if len(unb) else np.nan
    return t_dis, t_unb

def ms(a):
    a = np.asarray(a, float); f = a[np.isfinite(a)]
    if not len(f): return '     nan       '
    return f'{f.mean():8.3f} +- {f.std(ddof=1) if len(f) > 1 else 0:6.3f}'

for arg in sys.argv[1:]:
    model, runs = arg.split('=', 1); runs = runs.split(',')
    ds = [dict(np.load(os.path.join(r, 'infall_ana.npz'))) for r in runs]
    td = [times_of(d) for d in ds]
    print(f'\nSUMMARY {model}: {len(runs)} runs ({", ".join(os.path.basename(r) for r in runs)})')
    print(f'SUMMARY {model} t_dis (Gyr) {ms([x[0] for x in td])}   per run {[round(float(x[0]), 2) for x in td]}')
    print(f'SUMMARY {model} t_unb (Gyr) {ms([x[1] for x in td])}   per run {[round(float(x[1]), 2) for x in td]}')
    for T in TIMES:
        vals = []
        for k, u, lab in Q:
            col = []
            for d in ds:
                i = np.argmin(abs(d['t'] - T))
                if abs(d['t'][i] - T) < 1e-3: col.append(d[k][i] / u)
            vals.append(f'{lab} {ms(col)}' if col else '')
        if any(vals): print(f'SUMMARY {model} t {T:4.1f}  ' + '  '.join(vals))
