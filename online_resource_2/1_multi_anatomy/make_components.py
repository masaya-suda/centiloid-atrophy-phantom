"""Pre-blurred PET components (cerebral GM, cerebellar GM, WM+glia; FWHM 4/6/8 mm) for one anatomy,
same definitions as the baseline phantom_spm components. Output: <anat>/spm_pkg/components/<cond>_fwhm<F>_<cer|cbl|wm>.nii.gz
and <anat>/spm_pkg/model_v3/<cond>/MRI_T1_SPGR_approx.nii.gz (copied)."""
import sys, os, shutil, numpy as np
from scipy import ndimage as ndi
sys.path.insert(0, '<WORK>/v3')
from nii import load, save
D = sys.argv[1]
conds = ['F0','F1','F2','F3','F4','C10','C15','C20','F4_V25','F4_V50']
cb = np.load(f'{D}/WC.npy') > 0.01
P = f'{D}/spm_pkg'; os.makedirs(f'{P}/components', exist_ok=True)
for n in conds:
    GM, A, _ = load(f'{D}/model_v3/{n}/GM_fraction.nii.gz')
    WM = load(f'{D}/model_v3/{n}/WM_fraction.nii.gz')[0]; GL = load(f'{D}/model_v3/{n}/glial_fraction.nii.gz')[0]
    comps = dict(cer=GM * ~cb, cbl=GM * cb, wm=WM + GL)
    for f in [4, 6, 8]:
        for k, v in comps.items():
            save(ndi.gaussian_filter(v.astype(np.float32), f / 2.3548, mode='constant'), A, f'{P}/components/{n}_fwhm{f}_{k}.nii.gz')
    os.makedirs(f'{P}/model_v3/{n}', exist_ok=True)
    shutil.copy(f'{D}/model_v3/{n}/MRI_T1_SPGR_approx.nii.gz', f'{P}/model_v3/{n}/')
    print(D, n, flush=True)
