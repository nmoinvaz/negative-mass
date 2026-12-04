"""
#541 part 2 control: write a copy of a background file with a constant added to one stored component of y (the yp
rows are left as they are), the planted background error whose effect on the zero the replicate spread must show.

  indep_bg541_shift.py IN.npz OUT.npz COMP DELTA     COMP in psi|u|m|nu
"""
import sys
import numpy as np

src, out, comp, delta = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
d = dict(np.load(src, allow_pickle=True))
y = d['y'].copy()
y[('psi', 'u', 'm', 'nu').index(comp)] += delta
d['y'] = y
np.savez(out, **d)
print(f"wrote {out}: {comp} += {delta:g}")
