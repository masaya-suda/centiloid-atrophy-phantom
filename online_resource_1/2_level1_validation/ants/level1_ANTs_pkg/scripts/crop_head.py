"""Zero MR voxels more than 185 mm below the vertex (removes neck/shoulders that bias the initial alignment)."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/..')
from nii import load, save
from scipy import ndimage as ndi
a, A, _ = load(sys.argv[1]); a = np.squeeze(a)
s = ndi.gaussian_filter(a, 2); fg = s > 0.15 * np.percentile(s[s > 0], 99)
lab, n = ndi.label(fg); k = np.argmax(ndi.sum(fg, lab, range(1, n + 1))) + 1; fg = lab == k
idx = np.indices(a.shape).reshape(3, -1); z = (A[2, :3] @ idx + A[2, 3]).reshape(a.shape)
top = z[fg].max(); out = np.where(z > top - 185, a, 0).astype(np.float32)
# resample to 1.5 mm isotropic on the same axes (speeds every later step)
vs = np.sqrt((A[:3, :3] ** 2).sum(0)); f = vs / 1.5
shp = np.maximum(1, np.round(np.array(a.shape) * f)).astype(int)
B = A.copy(); B[:3, :3] = A[:3, :3] / f
# voxel centres: keep the physical extent; map new index -> old index
coords = np.indices(shp, dtype=np.float32).reshape(3, -1) / f[:, None] + ((1 / f - 1) / 2)[:, None]
B[:3, 3] = A[:3, :3] @ ((1 / f - 1) / 2) + A[:3, 3]
out = ndi.map_coordinates(ndi.gaussian_filter(out, np.maximum(0, (1 / f - 1)) * 0.5), coords, order=1).reshape(shp).astype(np.float32)
save(out, B, sys.argv[2]); print('vertex z', round(float(top), 1))
