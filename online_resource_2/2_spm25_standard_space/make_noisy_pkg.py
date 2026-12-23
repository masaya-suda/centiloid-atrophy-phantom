"""SPM25 inputs with a noisy synthetic T1 (Gaussian SD 20 = 2% of the WM signal; one fixed noise field per anatomy,
identical for all its conditions). PET components are unchanged (same recipe as the baseline phantom_spm components).
Output: <OUTPUT>/spm_noise/<anat>/{model_v3/<cond>/MRI_T1_SPGR_approx.nii.gz, components/...}"""
import sys, os, numpy as np
from scipy import ndimage as ndi
H = '<WORK>/'
sys.path.insert(0, H + 'v3'); from nii import load, save
OUT = '<OUTPUT>/spm_noise'
anat = sys.argv[1]; d = H + ('v3' if anat == 'ref' else 'anat/' + anat)
with_comp = anat == 'ref'          # new anatomies' components are already on the Mac
conds = ['F0','F1','F2','F3','F4','C10','C15','C20','F4_V25','F4_V50']
cb = np.load(f'{d}/WC.npy') > 0.01
noise = None
for n in conds:
    m, A, _ = load(f'{d}/model_v3/{n}/MRI_T1_SPGR_approx.nii.gz')
    if noise is None: noise = np.random.default_rng(20261105).normal(0, 20, m.shape).astype(np.float32)
    o = f'{OUT}/{anat}/model_v3/{n}'; os.makedirs(o, exist_ok=True); save(m + noise, A, f'{o}/MRI_T1_SPGR_approx.nii.gz')
    if with_comp:
        GM = load(f'{d}/model_v3/{n}/GM_fraction.nii.gz')[0]; WM = load(f'{d}/model_v3/{n}/WM_fraction.nii.gz')[0]; GL = load(f'{d}/model_v3/{n}/glial_fraction.nii.gz')[0]
        os.makedirs(f'{OUT}/{anat}/components', exist_ok=True)
        for f in [4, 6, 8]:
            for k, v in dict(cer=GM * ~cb, cbl=GM * cb, wm=WM + GL).items():
                save(ndi.gaussian_filter(v.astype(np.float32), f / 2.3548, mode='constant'), A, f'{OUT}/{anat}/components/{n}_fwhm{f}_{k}.nii.gz')
    print(anat, n, flush=True)
