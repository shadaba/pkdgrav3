"""Stock SMX_DENSITY smooth (no SIDM) on a tipsy file: pkdgrav3 stock_density.py FILE"""
import sys
import PKDGRAV as msr
from PKDGRAV import SMOOTH_TYPE
time = msr.load(sys.argv[1], bDoDensity=True, bPeriodic=True, bEwald=False, bDoGravity=False)
msr.domain_decompose(); msr.build_tree()
msr.smooth(SMOOTH_TYPE.SMOOTH_TYPE_DENSITY, n=32, time=time)
print("DENSONLY OK")
