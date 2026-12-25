#!/usr/bin/env python3
"""Restores of one checkpoint against the run that wrote it, and against each other (restore128.pbs): SIDM events
and evaluated (active) particles step by step from the checkpoint step S0 on, and the last outputs particle by
particle.

The event total is restored with the checkpoint, so a run's total after step S0 + k less the first run's total after
step S0 is its number of events in steps S0+1 .. S0+k. Each run is compared with the first (the run that wrote the
checkpoint) and, from the third on, with the second (the first restore): restores share the restored state, so
their draws are the same and a domain count that changes the results shows against the second run. Positions: the
quantised positions of the compressed snapshots, particle by particle (matched by ID).

usage: python compare_restore.py <post-process dir> <S0> RUN=DIR[,LOG] RESTORE=DIR[,LOG] ...   (default LOG:
DIR/run.log; runs without DIR/snapnames.txt get no position comparison)
"""
import os
import re
import sys

import numpy as np

GRAV = re.compile(r'Calculating Gravity, Step:([0-9.]+)')
SIDM = re.compile(r'SIDM: active (\d+) events \d+ \(total (\d+)\)')


def totals(log):
    """{step: event total after the step's last SIDM sub-step}, {step: [active of each sub-step]}, assertion lines."""
    tot, act, asrt, st = {}, {}, 0, None
    for line in open(log, errors='replace'):
        asrt += 'Assertion' in line
        g = GRAV.search(line)
        if g:
            st = int(float(g.group(1)))
            continue
        m = SIDM.match(line)
        if m and st is not None:
            tot[st] = int(m.group(2))
            act.setdefault(st, []).append(int(m.group(1)))
    return tot, act, asrt


def at(tot, s):
    """Total after step s (after the last step up to s that has SIDM lines; a run restored from the first run's
    checkpoint at S0 has none up to S0, and its total there is the first run's)."""
    ks = [k for k in tot if k <= s]
    return tot[max(ks)] if ks else base


def per(tt, s):
    return tt[s] - at(tt, s - 1)


def lead(seq):
    """Number of leading True values."""
    n = 0
    for v in seq:
        if not v:
            break
        n += 1
    return n


def last_output(d):
    sys.path.insert(0, post)
    from pkcreader import PkcSnapshot
    step = open(d + '/snapnames.txt').read().split()[-1]
    s = PkcSnapshot(d + '/compressed/snap.' + step)
    r = s.read(fields=('pos', 'ids'))
    o = np.argsort(r['ids'])
    return step, s.Lbox, r['ids'][o], r['pos'][o].astype(np.float64)


def against(n, m):
    t, act, asrt = data[n]
    tm, actm, _ = data[m]
    steps = [s for s in range(s0 + 1, end + 1) if s in t and s in tm]
    if not steps:
        print('%s: no SIDM steps after %d' % (n, s0))
        return
    se = lead(per(t, s) == per(tm, s) for s in steps)
    sa = lead(act[s] == actm[s] for s in steps)
    first = ' (first difference at step %d)' % steps[se] if se < len(steps) else ''
    nsub = sum(len(act[s]) for s in steps)
    nsub_m = sum(len(actm[s]) for s in steps)
    a, b = at(t, end) - base, at(tm, end) - base
    print('%s against %s: per-step events equal in the first %d of %d steps%s, active counts in the first %d; '
          'max |total difference| %d; SIDM sub-steps %d / %d; assertion lines %d; steps %d..%d: %d against %d events '
          '(%+.2f%%, sd of the difference of two independent Poisson counts %.2f%%)'
          % (n, m, se, len(steps), first, sa, max(abs(t[s] - tm[s]) for s in steps), nsub, nsub_m, asrt, s0 + 1,
             end, a, b, 100.0 * (a / b - 1), 100.0 * np.sqrt(a + b) / b))


def positions(n, m):
    if n not in outs or m not in outs:
        return
    s, L, i, x = outs[n]
    sm, _, im, xm = outs[m]
    if not np.array_equal(i, im):
        print('%s step %s: IDs differ from %s\'s' % (n, s, m))
        return
    d = x - xm
    d -= L * np.round(d / L)
    r = np.sqrt((d ** 2).sum(axis=1))
    print('%s step %s against %s step %s: same %d IDs; positions identical (all 3 quantised coordinates) for %.4f%% '
          'of the particles; |dx| rms %.3g, 99.9th percentile %.3g, max %.3g kpc/h'
          % (n, s, m, sm, i.size, 100.0 * np.mean(r == 0), 1e3 * np.sqrt(np.mean(r ** 2)),
             1e3 * np.percentile(r, 99.9), 1e3 * r.max()))


post, s0 = sys.argv[1], int(sys.argv[2])
runs = []
for spec in sys.argv[3:]:
    name, rest = spec.split('=', 1)
    parts = rest.split(',')
    runs.append((name, parts[0], parts[1] if len(parts) > 1 else parts[0] + '/run.log'))
data = {n: totals(log) for n, _, log in runs}
for n, _, log in runs:
    if not data[n][0]:
        print('%s: no SIDM lines in %s, left out' % (n, log))
runs = [r for r in runs if data[r[0]][0]]
names = [n for n, _, _ in runs]
pairs = [(n, names[0]) for n in names[1:]] + [(n, names[1]) for n in names[2:]]
base = data[names[0]][0][s0]
end = min(max(data[n][0]) for n in names)
print('events in steps %d .. S (totals less %s\'s %d after step %d):' % (s0 + 1, names[0], base, s0))
print('     S ' + ''.join('%8s' % n for n in names) + ''.join('  %7s' % ('%s-%s' % p) for p in pairs))
for k in sorted({k for k in (1, 2, 3, 5, 10, 20, 30, 50, 75, 100) if s0 + k <= end} | {end - s0}):
    ev = {n: at(data[n][0], s0 + k) - base for n in names}
    print('  %4d ' % (s0 + k) + ''.join('%8d' % ev[n] for n in names)
          + ''.join('  %+7d' % (ev[n] - ev[m]) for n, m in pairs))
for n, m in pairs:
    against(n, m)
outs = {n: last_output(d) for n, d, _ in runs if os.path.exists(d + '/snapnames.txt')}
for n, m in pairs:
    positions(n, m)
