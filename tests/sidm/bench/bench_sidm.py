"""SIDM cost benchmark, all particles active on a clustered snapshot.
Run: pkdgrav3 -sz 8 bench_sidm.py SNAPSHOT NREP (e.g. the z = 0 snapshot of test5_cosmo s1, 128^3).
Prints the wall time per call of a stock 32-neighbour SMX_DENSITY pass, of SIDM sub-steps and of gravity.
Mac M4 Pro, 8 threads, 128^3 z = 0: SMX_DENSITY 0.65 s, SIDM sub-step 0.45 / 0.77 / 1.37 s for
nSIDMNeighbors = 16 / 32 / 64, gravity 0.59 s."""
import sys, time as wall
import PKDGRAV as msr
from PKDGRAV import SMOOTH_TYPE
fn, nrep = sys.argv[1], int(sys.argv[2])
t0 = msr.load(fn, bDoSIDM=True, bPeriodic=True, bEwald=False, bDoGravity=True, bMemUnordered=False,
              dSIDMCrossSection=1e-3, nSIDMNeighbors=32, dTheta=0.7, dSoft=1.5625e-4)
msr.domain_decompose(); msr.build_tree()
def timeit(label, f, n=1):
    s = wall.time()
    for _ in range(n): f()
    print(f'BENCH {label:28s} {(wall.time() - s) / n:8.3f} s per call', flush=True)
timeit('stock SMX_DENSITY kNN 32', lambda: msr.smooth(SMOOTH_TYPE.SMOOTH_TYPE_DENSITY, n=32, time=t0))
k = [0]
def sidm():
    k[0] += 1; msr.sidm_scatter(time=t0 + 1e-3 * k[0], delta=1e-3)
timeit('SIDM sub-step (first: kNN)', sidm)
timeit('SIDM sub-step (bucket gather)', sidm, nrep)
timeit('gravity', lambda: msr.gravity(time=t0, delta=0.0, theta=0.7))
