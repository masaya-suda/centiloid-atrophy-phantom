"""Stability (pairwise correlation of normalized T1 across 8 conditions) for the noisy-MRI SPM25 run."""
import sys, itertools, json, numpy as np
sys.path.insert(0, '<WORK>/v3')
from nii import load
N = '<INPUT>/Analysis/multi_anatomy/spm_noise'
T = load('<INPUT>/spm/canonical/avg152T1.nii')[0]; brain = T > np.percentile(T, 60)
conds = ['F0', 'F1', 'F2', 'F3', 'F4', 'C10', 'C15', 'C20']
out = {}
for an in ['ref', 's04', 's05', 's06', 's18']:
    I = {c: np.nan_to_num(load(f'{N}/{an}/work/{c}/wmr.nii')[0]) for c in conds}
    M = np.array([[np.corrcoef(I[a][brain], I[b][brain])[0, 1] for b in conds] for a in conds])
    off = M[~np.eye(len(conds), dtype=bool)]
    out[an] = dict(min=round(float(off.min()), 3), median=round(float(np.median(off)), 3),
                   per_cond_median={c: round(float(np.median(np.delete(M[i], i))), 3) for i, c in enumerate(conds)})
    print(an, out[an]['min'], out[an]['median'], out[an]['per_cond_median'])
json.dump(out, open('<WORK>/spmqc_multi/stability_noise_run.json', 'w'), indent=1)
