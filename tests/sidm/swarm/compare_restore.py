#!/usr/bin/env python3
"""Restores of one checkpoint against the run that wrote it (restore128.pbs): SIDM events step by step from the
checkpoint step S0 on, and the last outputs particle by particle.

The event total is restored with the checkpoint, so a run's total after step S0 + k less the reference's total after
step S0 is its number of events in steps S0+1 .. S0+k. Positions: the quantised positions of the compressed snapshots,
particle by particle (matched by ID), against the reference's.

usage: python compare_restore.py <post-process dir> <S0> REF=DIR[,LOG] NAME=DIR[,LOG] ...   (default LOG: DIR/run.log;
runs without DIR/snapnames.txt get no position comparison)
"""
import os
import re
import sys

import numpy as np

GRAV = re.compile(r'Calculating Gravity, Step:([0-9.]+)')
SIDM = re.compile(r'SIDM: active \d+ events \d+ \(total (\d+)\)')


def totals(log):
    """{step: event total after the step's last SIDM sub-step}, {step: SIDM sub-steps}, assertion lines."""
    tot, sub, asrt, st = {}, {}, 0, None
    for line in open(log, errors='replace'):
        asrt += 'Assertion' in line
        g = GRAV.search(line)
        if g:
            st = int(float(g.group(1)))
            continue
        m = SIDM.match(line)
        if m and st is not None:
            tot[st] = int(m.group(1))
            sub[st] = sub.get(st, 0) + 1
    return tot, sub, asrt


def at(tot, s):
    """Total after step s (after the last step up to s that has SIDM lines; a run restored from the reference's
    checkpoint at S0 has none up to S0, and its total there is the reference's)."""
    ks = [k for k in tot if k <= s]
    return tot[max(ks)] if ks else base


def last_output(d, post):
    sys.path.insert(0, post)
    from pkcreader import PkcSnapshot
    step = open(d + '/snapnames.txt').read().split()[-1]
    s = PkcSnapshot(d + '/compressed/snap.' + step)
    r = s.read(fields=('pos', 'ids'))
    o = np.argsort(r['ids'])
    return step, s.Lbox, r['ids'][o], r['pos'][o].astype(np.float64)


post, s0 = sys.argv[1], int(sys.argv[2])
runs = []
for spec in sys.argv[3:]:
    name, rest = spec.split('=', 1)
    parts = rest.split(',')
    runs.append((name, parts[0], parts[1] if len(parts) > 1 else parts[0] + '/run.log'))
names = [n for n, _, _ in runs]
ref, others = names[0], names[1:]
data = {n: totals(log) for n, _, log in runs}
tr = data[ref][0]
base = tr[s0]
end = min(max(data[n][0]) for n in names)
print('events in steps %d .. S (totals less %s\'s %d after step %d):' % (s0 + 1, ref, base, s0))
print('     S ' + ''.join('%8s' % n for n in names) + ''.join('  %6s-%s' % (n, ref) for n in others))
for k in sorted({k for k in (1, 2, 3, 5, 10, 20, 30, 50, 75, 100) if s0 + k <= end} | {end - s0}):
    ev = {n: at(data[n][0], s0 + k) - base for n in names}
    print('  %4d ' % (s0 + k) + ''.join('%8d' % ev[n] for n in names)
          + ''.join('  %+9d' % (ev[n] - ev[ref]) for n in others))


def per(tt, s):
    return tt[s] - at(tt, s - 1)


for n in others:
    t, sub, asrt = data[n]
    steps = [s for s in range(s0 + 1, end + 1) if s in t and s in tr]
    if not steps:
        print('%s: no SIDM steps after %d' % (n, s0))
        continue
    same = 0
    for s in steps:
        if per(t, s) != per(tr, s):
            break
        same += 1
    first = ' (first difference at step %d)' % steps[same] if same < len(steps) else ''
    nsub = sum(v for s, v in sub.items() if s0 < s <= end)
    nsub_r = sum(v for s, v in data[ref][1].items() if s0 < s <= end)
    a, b = at(t, end) - base, at(tr, end) - base
    print('%s: per-step events equal to %s\'s in the first %d of %d steps%s; max |total - %s\'s| %d; SIDM sub-steps '
          '%d / %d; assertion lines %d; steps %d..%d: %d against %d events (%+.2f%%, sd of the difference of two '
          'independent Poisson counts %.2f%%)'
          % (n, ref, same, len(steps), first, ref, max(abs(t[s] - tr[s]) for s in steps), nsub, nsub_r, asrt,
             s0 + 1, end, a, b, 100.0 * (a / b - 1), 100.0 * np.sqrt(a + b) / b))
outs = {n: last_output(d, post) for n, d, _ in runs if os.path.exists(d + '/snapnames.txt')}
if ref in outs:
    sr, L, ir, xr = outs[ref]
    for n in others:
        if n not in outs:
            continue
        s, _, i, x = outs[n]
        if not np.array_equal(i, ir):
            print('%s step %s: IDs differ from %s\'s' % (n, s, ref))
            continue
        d = x - xr
        d -= L * np.round(d / L)
        r = np.sqrt((d ** 2).sum(axis=1))
        print('%s step %s against %s step %s: same %d IDs; positions identical (all 3 quantised coordinates) for '
              '%.4f%% of the particles; |dx| rms %.3g, 99.9th percentile %.3g, max %.3g kpc/h'
              % (n, s, ref, sr, i.size, 100.0 * np.mean(r == 0), 1e3 * np.sqrt(np.mean(r ** 2)),
                 1e3 * np.percentile(r, 99.9), 1e3 * r.max()))
