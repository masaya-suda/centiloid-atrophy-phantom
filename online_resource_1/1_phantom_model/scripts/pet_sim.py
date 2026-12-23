"""Noise-free simulated amyloid PET from known tissue fractions (linear superposition).

Activity A(x) = cT*GM_cerebral + 1.0*GM_cerebellar + cW*(WM+glia) + cX*extracranial; CSF = 0.
Concentrations are FIXED per tissue (not total activity). Because blurring and ROI averaging are
linear, each component is blurred once per FWHM and ROI means are combined algebraically.
Truth levels:
  T_tissue : cT / reference tissue mean (design value; constant across conditions)
  T_inf    : SUVR of the unblurred fractional image in the same VOIs (tissue-fraction effect only)
  M        : SUVR after Gaussian PSF (FWHM) and voxelisation (1 mm, or 2 mm block averaging)
"""
import sys, json, numpy as np
from scipy import ndimage as ndi
sys.path.insert(0, '.')
from nii import load

V2 = '<WORK>/m/model/'
T0 = np.load('T0.npy'); CTX = np.load('CTX.npy'); WC = np.load('WC.npy')
cb = WC > 0.01
FWHMS = [0, 3, 4, 5, 6, 8]
EXTRA = [0, 4, 5, 6, 7, 9]


def comps_v3(n):
    T = np.load(f'model_v3/{n}/_T.npy')
    GM = T[..., 2]
    return dict(cer=GM * ~cb, cbl=GM * cb, wm=T[..., 3] + T[..., 8], ext=T[..., EXTRA[1:]].sum(-1)), GM


def comps_v2(g):
    GM, _, _ = load(V2 + f'grade_{g}/GM_fraction.nii.gz'); WM, _, _ = load(V2 + f'grade_{g}/WM_fraction.nii.gz')
    ext = T0[..., EXTRA[1:]].sum(-1)  # v2 keeps extracranial classes fixed
    gli = np.clip(1 - GM - WM - load(V2 + f'grade_{g}/CSF_fraction.nii.gz')[0] - T0[..., EXTRA].sum(-1), 0, None)
    return dict(cer=GM * ~cb, cbl=GM * cb, wm=WM + gli, ext=ext), GM


def block2(a, off):
    a = a[off:, off:, off:]; s = [d // 2 * 2 for d in a.shape]; a = a[:s[0], :s[1], :s[2]]
    return a.reshape(s[0] // 2, 2, s[1] // 2, 2, s[2] // 2, 2).mean((1, 3, 5))


def roi_means(comps, GM):
    rois = {'CTX': CTX, 'WC': WC.astype(np.float32),
            'CTX_GMmask': CTX * (GM >= 0.5),           # native GM-masked target (MRI-derived)
            'CTX_GMmask_F0': CTX * (T0[..., 2] >= 0.5)}  # mask fixed at baseline segmentation
    out = {}
    for f in FWHMS:
        sig = f / 2.3548
        bl = {k: (ndi.gaussian_filter(v, sig, mode='constant') if f else v) for k, v in comps.items()}
        for vox, off in [('1mm', None), ('2mm_p0', 0), ('2mm_p1', 1)]:
            for rn, w in rois.items():
                if off is None: ww, bb = w, bl
                else: ww, bb = block2(w, off), {k: block2(v, off) for k, v in bl.items()}
                s = ww.sum()
                out[f'{f}|{vox}|{rn}'] = {k: float((ww * v).sum() / s) for k, v in bb.items()}
    return out


if __name__ == '__main__':
    res = {}
    for n in ['F0', 'F1', 'F2', 'F3', 'F4', 'C10', 'C15', 'C20', 'F4_V25', 'F4_V50']:
        c, GM = comps_v3(n); res['v3_' + n] = roi_means(c, GM); print('done', n, flush=True)
    for g in range(5):
        c, GM = comps_v2(g); res[f'v2_G{g}'] = roi_means(c, GM); print('done v2', g, flush=True)
    json.dump(res, open('pet_component_means.json', 'w'))
