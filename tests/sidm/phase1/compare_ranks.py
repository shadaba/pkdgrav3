"""Compare phase1_arrays.npz from several runs (different MPI rank counts) for exact equality."""
import sys
import numpy as np
ref = np.load(sys.argv[1] + '/phase1_arrays.npz')
ok = True
for d in sys.argv[2:]:
    b = np.load(d + '/phase1_arrays.npz')
    for k in ref.files:
        same = np.array_equal(ref[k], b[k]); ok &= same
        print(f'PHASE1-MPI {d:>10s} {k:8s} ' + ('identical' if same else f'max rel diff {np.max(np.abs(ref[k]-b[k])/np.abs(ref[k])):.3e}'))
print('PHASE1-MPI RESULT', 'PASS' if ok else 'FAIL')
