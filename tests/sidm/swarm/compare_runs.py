#!/usr/bin/env python3
"""Compare SIDM runs of one set-up (pipeline run directories, e.g. of multinode128.pbs and spread128.pbs).

From the pkdgrav3 logs: SIDM sub-steps, events, max P, assertion lines, and the cumulative events at every 100th
step. The per-run event total is restored with a checkpoint, so a restarted run's total is that of its last log; its
logs are read in order and the first value at a step is kept. From the last output of each run: CIC P(k) on a 128^3
grid up to k_Nyquist / 2 against the first run, and the sorted particle IDs.

usage: python compare_runs.py <post-process dir> NAME=DIR[,LOG,LOG...] ...   (default LOG: DIR/run.full.log; runs
without outputs, DIR/snapnames.txt, get no P(k))
"""
import glob
import os
import re
import sys

import numpy as np

GRAV = re.compile(r'Calculating Gravity, Step:([0-9.]+)')
SIDM = re.compile(r'SIDM: active \d+ events \d+ \(total (\d+)\).* max P ([0-9.e+-]+)')


def sidm(logs):
    """Sub-steps, final event total, max P, assertion lines, {step: total before that step} every 100 steps."""
    sub = asrt = tot = 0
    mp = 0.0
    at = {}
    for f in logs:
        for line in open(f, errors='replace'):
            asrt += 'Assertion' in line
            g = GRAV.search(line)
            if g:
                st = int(float(g.group(1)))
                if st % 100 == 0 and st not in at:
                    at[st] = tot
                continue
            m = SIDM.match(line)
            if m:
                sub += 1
                tot = int(m.group(1))
                mp = max(mp, float(m.group(2)))
    return sub, tot, mp, asrt, at


def pk(d, ng=128):
    """CIC P(k) of the last output and the sorted IDs."""
    sys.path.insert(0, sys.argv[1])
    from pkcreader import PkcSnapshot
    step = open(d + '/snapnames.txt').read().split()[-1]
    s = PkcSnapshot(glob.glob(d + '/compressed')[0] + '/snap.' + step)
    r = s.read(fields=('pos', 'ids'))
    x = r['pos'].astype(np.float64) / s.Lbox * ng
    i = np.floor(x).astype(np.int64)
    f = x - i
    rho = np.zeros(ng ** 3)
    for dx in (0, 1):
        for dy in (0, 1):
            for dz in (0, 1):
                w = ((f[:, 0] if dx else 1 - f[:, 0]) * (f[:, 1] if dy else 1 - f[:, 1])
                     * (f[:, 2] if dz else 1 - f[:, 2]))
                ix = (((i[:, 0] + dx) % ng) * ng + (i[:, 1] + dy) % ng) * ng + (i[:, 2] + dz) % ng
                rho += np.bincount(ix, weights=w, minlength=ng ** 3)
    dk = np.fft.rfftn(rho.reshape(ng, ng, ng) / rho.mean() - 1)
    kf = 2 * np.pi / s.Lbox
    q = np.fft.fftfreq(ng, 1.0 / ng)
    kk = kf * np.sqrt(q[:, None, None] ** 2 + q[None, :, None] ** 2 + np.fft.rfftfreq(ng, 1.0 / ng)[None, None, :] ** 2)
    edges = np.linspace(kf, np.pi * ng / s.Lbox / 2, 13)
    b = np.digitize(kk.ravel(), edges)
    p = np.abs(dk.ravel()) ** 2
    return step, s.redshift, 0.5 * (edges[1:] + edges[:-1]), np.array([p[b == j].mean() for j in range(1, 13)]), \
        np.sort(r['ids'])


runs = []
for spec in sys.argv[2:]:
    name, rest = spec.split('=', 1)
    parts = rest.split(',')
    runs.append((name, parts[0], parts[1:] or [parts[0] + '/run.full.log']))
ref = runs[0][0]
tab, fin = {}, {}
for name, d, logs in runs:
    sub, fin[name], mp, asrt, tab[name] = sidm(logs)
    print('%s: SIDM sub-steps %d, events %d, max P %.4g, assertion lines %d (%d logs)'
          % (name, sub, fin[name], mp, asrt, len(logs)))
others = [n for n, _, _ in runs[1:]]
print('cumulative events before the step, and relative to %s:' % ref)
print('  step ' + ''.join('%9s' % n for n, _, _ in runs) + ''.join('  %s/%s-1' % (n, ref) for n in others))
for st in sorted(tab[ref]):
    if all(st in tab[n] for n in others):
        b = tab[ref][st]
        print('  %4d ' % st + ''.join('%9d' % tab[n][st] for n, _, _ in runs)
              + ''.join('  %+8.2f%%' % (100.0 * (tab[n][st] / b - 1) if b else 0.0) for n in others))
for n in others:
    print('final %s against %s: %+.2f%% (sd of the difference of two independent Poisson counts %.2f%%)'
          % (n, ref, 100.0 * (fin[n] / fin[ref] - 1), 100.0 * np.sqrt(fin[n] + fin[ref]) / fin[ref]))
P = {name: pk(d) for name, d, _ in runs if os.path.exists(d + '/snapnames.txt')}
if ref not in P:
    sys.exit('no outputs of %s: no P(k)' % ref)
others = [n for n in others if n in P]
sr, zr, k, pr, ir = P[ref]
for n in others:
    s, z, _, p, i = P[n]
    print('%s step %s z %.4f against %s step %s z %.4f: particles %d / %d, same IDs %s; max |P/P_%s - 1| %.2e for '
          'k <= %.2f h/Mpc' % (n, s, z, ref, sr, zr, i.size, ir.size, np.array_equal(i, ir), ref,
                               np.max(np.abs(p / pr - 1)), k[-1]))
print('  k h/Mpc ' + ''.join('  %s/%s-1' % (n, ref) for n in others))
for j in range(len(k)):
    print('  %6.3f ' % k[j] + ''.join('  %+9.2e' % (P[n][3][j] / pr[j] - 1) for n in others))
