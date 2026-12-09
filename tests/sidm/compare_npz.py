"""Bitwise comparison of the arrays in NAME.npz across run directories: compare_npz.py NAME REFDIR DIR..."""
import sys
import numpy as np
name, ref, others = sys.argv[1], sys.argv[2], sys.argv[3:]
a = np.load(f'{ref}/{name}.npz')
ok = True
for d in others:
    b = np.load(f'{d}/{name}.npz')
    for k in a.files:
        same = np.array_equal(a[k], b[k]); ok &= same
        print(f'COMPARE {d:>12s} {k:6s} ' + ('identical' if same else f'max abs diff {np.max(np.abs(a[k].astype(float) - b[k].astype(float))):.3e}'))
print('COMPARE RESULT', 'PASS' if ok else 'FAIL')
