import PKDGRAV as msr
from PKDGRAV import PKD_FIELD, SMOOTH_TYPE
time = import sys; msr.load(sys.argv[1], bDoDensity=True, bPeriodic=True, bEwald=False, bDoGravity=False)
msr.domain_decompose(); msr.build_tree()
msr.smooth(SMOOTH_TYPE.SMOOTH_TYPE_DENSITY, n=32, time=time)
print("DENSONLY OK")
