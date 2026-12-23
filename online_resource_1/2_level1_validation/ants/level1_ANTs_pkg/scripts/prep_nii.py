"""Write squeezed 3D float32 NIfTI copies (GAAIN files are big-endian with a singleton 4th dim)."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/..')
from nii import load, save
src, dst = sys.argv[1], sys.argv[2]
a, A, h = load(src)
if abs(np.linalg.det(A[:3, :3])) < 1e-6:   # no qform/sform (codes 0): Analyze-style, same axis signs as the other GAAIN PET files
    p = h['pixdim']; A = np.diag([-p[1], -p[2], p[3], 1.0])
a = np.nan_to_num(np.squeeze(a)).astype(np.float32)
if a.ndim == 4: a = a.mean(-1)
save(a, A, dst)
