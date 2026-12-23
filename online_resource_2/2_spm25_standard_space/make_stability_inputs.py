"""Inputs for the SPM25 normalisation-stability test (diagnostic only; original files untouched).
Variants per anatomy/condition:
  strip : synthetic T1 x (GM+WM+CSF+glia) -> extracranial tissue removed
  noise : synthetic T1 + Gaussian noise (SD 20 = 2% of WM signal), same seed for every condition
Output: OUT/<variant>/<anat>_<cond>/mr.nii.gz"""
import sys, os, numpy as np
sys.path.insert(0, '<WORK>/v3')
from nii import load, save
H = '<WORK>/'
OUT = '<OUTPUT>/spm_stability'
anats = {'s04': H + 'anat/s04', 's18': H + 'anat/s18', 'ref': H + 'v3'}
conds = ['F0', 'F2', 'F4', 'C20']
for a, d in anats.items():
    for c in conds:
        m, A, _ = load(f'{d}/model_v3/{c}/MRI_T1_SPGR_approx.nii.gz')
        f = sum(load(f'{d}/model_v3/{c}/{k}_fraction.nii.gz')[0] for k in ['GM', 'WM', 'CSF', 'glial'])
        rng = np.random.default_rng(12345)
        for v, img in [('strip', m * np.clip(f, 0, 1)), ('noise', m + rng.normal(0, 20, m.shape).astype(np.float32))]:
            o = f'{OUT}/{v}/{a}_{c}'; os.makedirs(o, exist_ok=True); save(img, A, f'{o}/mr.nii.gz')
        print(a, c, flush=True)
