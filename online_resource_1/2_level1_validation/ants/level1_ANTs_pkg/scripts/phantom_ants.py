"""Phantom through the ANTs standard-space pipeline (same MR->MNI settings as the Level-1 run).
For each condition: MR -> MNI (crop, N4, rigid+affine+SyN); PET components (blurred tissue maps on the MRI grid,
so no PET->MR step) are pulled to MNI with the same transforms and averaged in the 2-mm CTX/WC VOIs."""
import sys, os, json, subprocess, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); V3 = os.path.dirname(H)
sys.path.insert(0, V3)
from nii import load, save
from scipy import ndimage as ndi
A_ = '<WORK>/ants_dl/ants/ants-2.5.4/bin/'
TPL = '<INPUT>/spm/canonical/avg152T1.nii'
U = '<INPUT>/masks/standard_centiloid/'
CTX = load(U + 'voi_ctx_2mm.nii')[0] > 0.5; WCv = load(U + 'voi_WhlCbl_2mm.nii')[0] > 0.5
WC = np.load(V3 + '/WC.npy'); cb = WC > 0.01
env = dict(os.environ, ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=os.environ.get('NT', '2'))
conds = sys.argv[1:] or ['F0', 'F1', 'F2', 'F3', 'F4', 'C10', 'C15', 'C20', 'F4_V25', 'F4_V50']
outf = H + '/mni_phantom_components_ANTs.json'
res_all = json.load(open(outf)) if os.path.exists(outf) else {}
def sh(c): subprocess.run(c, shell=True, check=True, env=env, stdout=subprocess.DEVNULL)
for n in conds:
    O = f'{H}/phantom/{n}'; os.makedirs(O, exist_ok=True)
    mdir = f'{V3}/model_v3/{n}'
    sh(f'python3 {H}/crop_head.py {mdir}/MRI_T1_SPGR_approx.nii.gz {O}/mr_c.nii.gz')
    sh(f'{A_}N4BiasFieldCorrection -d 3 -i {O}/mr_c.nii.gz -o {O}/mr_n4.nii.gz -s 3 -b [200] -c [50x50x30,1e-6]')
    sh(f'{A_}antsRegistration -d 3 -o [{O}/mr2mni_,{O}/mr_mni.nii.gz] -r [{TPL},{O}/mr_n4.nii.gz,1] '
       f'-t Rigid[0.1] -m MI[{TPL},{O}/mr_n4.nii.gz,1,32,Regular,0.25] -c [500x250x100,1e-6,10] -f 8x4x2 -s 3x2x1vox '
       f'-t Affine[0.1] -m MI[{TPL},{O}/mr_n4.nii.gz,1,32,Regular,0.25] -c [500x250x100,1e-6,10] -f 8x4x2 -s 3x2x1vox '
       f'-t SyN[0.1,3,0] -m CC[{TPL},{O}/mr_n4.nii.gz,1,2] -c [100x70x20,1e-6,10] -f 4x2x1 -s 2x1x0vox -u 1 -z 1 -w [0.005,0.995]')
    GM, A, _ = load(f'{mdir}/GM_fraction.nii.gz')
    WM = load(f'{mdir}/WM_fraction.nii.gz')[0] + load(f'{mdir}/glial_fraction.nii.gz')[0]
    comps = {'cer': GM * ~cb, 'cbl': GM * cb, 'wm': WM}
    res = {}
    for f in [4, 6, 8]:
        for k, v in comps.items():
            save(ndi.gaussian_filter(v, f / 2.3548, mode='constant'), A, f'{O}/c.nii.gz')
            sh(f'{A_}antsApplyTransforms -d 3 -i {O}/c.nii.gz -r {TPL} -o {O}/cw.nii.gz -n Linear -t {O}/mr2mni_1Warp.nii.gz -t {O}/mr2mni_0GenericAffine.mat')
            w = np.squeeze(load(f'{O}/cw.nii.gz')[0])
            res[f'{f}|{k}|CTX'] = float(w[CTX].mean()); res[f'{f}|{k}|WC'] = float(w[WCv].mean())
    m = np.squeeze(load(f'{O}/mr_mni.nii.gz')[0]); t = load(TPL)[0]; msk = t > 0.2 * t.max()
    a = m[msk] - m[msk].mean(); b = t[msk] - t[msk].mean(); res['affine_ncc'] = float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))
    for fn in ['c.nii.gz', 'cw.nii.gz', 'mr_c.nii.gz']: os.remove(f'{O}/{fn}')
    res_all[n] = res; json.dump(res_all, open(outf, 'w')); print(n, 'done', round(res['affine_ncc'], 3), flush=True)
