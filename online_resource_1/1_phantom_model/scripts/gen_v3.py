"""v3 atrophy phantom: in-place tissue-replacement (GM/WM -> CSF) operators.

Design principles (addresses review items B1, B2, B7, B9):
  * No geometric resampling: every voxel keeps its position; only GM (or WM) fraction
    is converted to CSF inside the same voxel. GM and WM therefore can never increase
    anywhere (no tissue creation/stretching), extracranial classes are untouched, the
    10-class sum is preserved exactly, and PET VOIs need no deformation tracking.
  * Cortex: thinning from the CSF side of each cortical column. Depth is measured from
    the WM boundary (d_w); local thickness t = local max of d_w over GM. GM with
    d_w > (1 - r) t is converted, which also opens buried sulcal fundi.
  * Hippocampus/amygdala: peeling from the CSF-facing boundary (temporal horn,
    choroidal/hippocampal fissure, ambient cistern), so those CSF spaces enlarge.
  * Optional periventricular WM->CSF conversion for ventricular enlargement.
  * Dose metric: regional GM volume (material GM of the baseline atlas supports, mL),
    calibrated exactly by fixed-point iteration. Thickness/length are secondary.
"""
import sys, json, hashlib, time
import numpy as np
from scipy import ndimage as ndi
sys.path.insert(0, '.')
from nii import save

OUT = 'model_v3'
T0 = np.load('T0.npy'); A = np.load('A.npy'); o = A[:3, 3]
mats0 = dict(np.load('material_G0.npz')); CTX = np.load('CTX.npy'); WC = np.load('WC.npy')
vent = np.load('vent_mask.npy'); sig = np.load('mri_signals.npy')
GM0, WM0, CSF0, GLI0 = T0[..., 2], T0[..., 3], T0[..., 1], T0[..., 8]
WMx = WM0 + GLI0
REG = list(mats0)
CORT = ['entorhinal', 'temporal_association', 'posterior_association', 'frontal_association']
SUB = ['right_hippocampus', 'left_hippocampus', 'right_amygdala', 'left_amygdala']
sup = {k: mats0[k] > 1e-6 for k in REG}
h = 1.0  # soft-edge width (mm) of the conversion front = voxel size

# ---------- geometry fields (baseline, computed once) ----------
dw = ndi.distance_transform_edt(WMx < 0.5)                      # distance to WM (mm)
# outer boundary of each column: external CSF/background (PV-sensitive threshold) or the
# medial ridge of GM where two banks of a buried sulcus touch (local maximum of d_w).
ridge = (GM0 >= 0.5) & (dw >= 1.5) & (dw >= ndi.maximum_filter(dw, size=3) - 1e-6)
outer = ((T0[..., 1] + T0[..., 0]) >= 0.3) | ridge
dc = ndi.distance_transform_edt(~outer)
t_loc = np.clip(dw + dc, 0.5, 8.0)       # per-voxel column thickness estimate (mm)
_cs = CSF0 >= 0.3; _l, _n = ndi.label(_cs); _sz = ndi.sum(_cs, _l, range(1, _n + 1))
csf_conn = np.isin(_l, 1 + np.flatnonzero(_sz >= 200))           # drop isolated CSF specks inside structures
d_csf = ndi.distance_transform_edt(~csf_conn)                   # distance to connected CSF spaces
_zz = np.arange(T0.shape[2])[None, None, :] + o[2]
vent_sup = vent & (_zz > -12)                                   # lateral/3rd ventricles; temporal horns enlarge via hippocampal peel
d_vent = ndi.distance_transform_edt(~vent_sup)
protect = ndi.binary_dilation(WC > 0.01, iterations=4)          # cerebellum (+4 mm guard)
subc_any = np.zeros(GM0.shape, bool)
for k in SUB: subc_any |= sup[k]

# cortical region assignment: original supports + GM within 2 mm of a support
# (recovers cortical GM that the atlas fit labelled as cerebral WM)
lab = np.zeros(GM0.shape, np.int8)
for i, k in enumerate(CORT, 1): lab[sup[k]] = i
dist, (ix, iy, iz) = ndi.distance_transform_edt(lab == 0, return_indices=True)
lab_ext = np.where((lab == 0) & (dist <= 2.0) & (GM0 > 0.05) & ~subc_any, lab[ix, iy, iz], lab)
lab_ext[protect | subc_any] = 0
cortical_candidate = (GM0 > 0.01) & ~protect & ~subc_any & ~vent

# CTX-wide dose field (scenario C): smoothed CTX membership, cortical GM only.
# Striatum (deep GM) is excluded: only GM within 5 mm of non-ventricular CSF is cortex.
ext_csf = (CSF0 >= 0.3) & ~vent
near_ext = ndi.distance_transform_edt(~ext_csf) <= 5.0
ctx_field = np.clip(ndi.gaussian_filter(CTX, 2.0) / 0.5, 0, 1) * (cortical_candidate & near_ext)


def cortical_thinning(GM, rfield):
    """Fraction w of GM converted in each voxel for a thinning-fraction field r(x)."""
    w = np.clip((dw - (1.0 - rfield) * t_loc) / h, 0, 1)
    w[rfield <= 0] = 0
    return w


def peel_from_csf(region, delta):
    return np.where(region, np.clip((delta - d_csf) / h, 0, 1), 0.0)


def build(targets, ctx_target=0.0, vent_increase=0.0, max_iter=80, scale_init=None):
    ctx_r = 0.0
    """targets: dict region->fractional GM-volume loss. Returns tissue arrays + QC."""
    scale = dict(scale_init) if scale_init else {k: targets.get(k, 0.0) for k in CORT}
    base_ml = {k: mats0[k].sum() / 1000 for k in REG}
    # subcortical structures: independent bisection on CSF-side peel depth (disjoint supports)
    wsub = np.zeros(GM0.shape, np.float32); delta = {}
    for k in SUB:
        tk = targets.get(k, 0.0)
        if tk <= 0: delta[k] = 0.0; continue
        lo, hi = -1.0, 15.0
        for _ in range(60):
            dl = 0.5 * (lo + hi); wk = peel_from_csf(sup[k], dl)
            loss = (mats0[k] * wk).sum() / 1000 / base_ml[k]
            if loss < tk: lo = dl
            else: hi = dl
        delta[k] = dl; wsub = np.maximum(wsub, wk)
    def cortical_w(sc):
        r = np.zeros(GM0.shape, np.float32)
        for i, k in enumerate(CORT, 1): r[lab_ext == i] = sc[k]
        r = np.maximum(r, ctx_r * ctx_field); r[~cortical_candidate] = 0
        return cortical_thinning(GM0, r), r
    if not scale_init:  # disjoint label domains -> independent bisection per cortical group
        for i, k in enumerate(CORT, 1):
            tk = targets.get(k, 0.0)
            if tk <= 0: scale[k] = 0.0; continue
            lo, hi = 0.0, 0.95; dom = lab_ext == i
            for _ in range(50):
                sc = 0.5 * (lo + hi)
                w1 = np.where(dom & cortical_candidate, np.clip((dw - (1 - sc) * t_loc) / h, 0, 1), 0)
                if (mats0[k] * w1).sum() / 1000 / base_ml[k] < tk: lo = sc
                else: hi = sc
            scale[k] = sc
    if ctx_target > 0:  # CTX-wide scenario: calibrate uniform CTX-field thinning to a CTX GM loss
        ctxgm0 = (CTX * GM0).sum(); lo, hi = 0.0, 0.95
        for _ in range(40):
            ctx_r = 0.5 * (lo + hi); w1 = np.maximum(cortical_w(scale)[0], wsub)
            if 1 - (CTX * GM0 * (1 - w1)).sum() / ctxgm0 < ctx_target: lo = ctx_r
            else: hi = ctx_r
    wc_, rfield = cortical_w(scale)
    w = np.maximum(wc_, wsub)
    GM = GM0 * (1 - w)
    frac = np.divide(GM, GM0, out=np.ones_like(GM), where=GM0 > 0)
    ach = {k: float(1 - (mats0[k] * frac).sum() / 1000 / base_ml[k]) for k in REG}
    err = max([abs(ach[k] - targets[k]) for k in targets if targets[k] > 0] or [0.0])
    it = 0
    # ventricular enlargement: WM (and glia) -> CSF next to ventricles, exact target
    WM, GL = WM0.copy(), GLI0.copy()
    vent_csf0 = CSF0[vent].sum() / 1000
    dv = 0.0
    if vent_increase > 0:
        lo, hi = 0.0, 15.0
        for _ in range(50):
            dv = 0.5 * (lo + hi)
            wv = np.where(~vent & ~protect & (d_vent < 20), np.clip((dv - d_vent) / h, 0, 1), 0)
            gain = ((WM0 + GLI0) * wv).sum() / 1000 + (CSF0[vent].sum() * 0)
            # enlargement measured on the dilated ventricular support (vent + converted shell)
            if gain < vent_increase * vent_csf0: lo = dv
            else: hi = dv
        WM = WM0 * (1 - wv); GL = GLI0 * (1 - wv)
    CSF = 1 - (T0[..., [0, 4, 5, 6, 7, 9]].sum(-1)) - GM - WM - GL
    CSF = np.maximum(CSF, 0)
    qc = dict(iterations=it + 1, max_target_error=float(err),
              cortical_scale=scale, subcortical_peel_depth_mm=delta,
              ventricle_shell_mm=float(dv), ctx_field_thinning=float(ctx_r), achieved_GM_loss={k: float(v) for k, v in ach.items()})
    return GM, WM, GL, CSF, frac, qc


def write(name, GM, WM, GL, CSF, frac, qc, meta):
    d = f'{OUT}/{name}'; import os; os.makedirs(d + '/material_GM', exist_ok=True)
    T = T0.copy(); T[..., 1] = CSF; T[..., 2] = GM; T[..., 3] = WM; T[..., 8] = GL
    mri = np.einsum('...k,k->...', T, sig).astype(np.float32)
    for arr, nm in [(GM, 'GM'), (WM, 'WM'), (CSF, 'CSF')]: save(arr, A, f'{d}/{nm}_fraction.nii.gz')
    save(GL, A, f'{d}/glial_fraction.nii.gz'); save(mri, A, f'{d}/MRI_T1_SPGR_approx.nii.gz')
    for k in REG: save(mats0[k] * frac, A, f'{d}/material_GM/{k}_GM_fraction.nii.gz')
    np.save(f'{d}/_T.npy', T.astype(np.float32))
    # numerical QC
    q = dict(name=name, **meta, **qc)
    q['sum_error_max'] = float(np.abs(T.sum(-1) - 1).max())
    q['min_fraction'] = float(T.min()); q['max_fraction'] = float(T.max())
    q['GM_increase_voxels'] = int((GM > GM0 + 1e-7).sum()); q['WM_increase_voxels'] = int((WM > WM0 + 1e-7).sum())
    q['extracranial_max_change'] = float(np.abs(T[..., [0, 4, 5, 6, 7, 9]] - T0[..., [0, 4, 5, 6, 7, 9]]).max())
    q['cerebellum_WC_GM_WM_CSF_ml'] = [float((WC * x).sum() / 1000) for x in (GM, WM, CSF)]
    q['total_ml'] = {k: float(x.sum() / 1000) for k, x in [('GM', GM), ('WM', WM + GL), ('CSF', CSF)]}
    q['ventricle_mask_CSF_ml'] = float(CSF[vent].sum() / 1000)
    shell = ndi.binary_dilation(vent, iterations=3)
    q['ventricle_plus3mm_CSF_ml'] = float(CSF[shell].sum() / 1000)
    q['CTX_fixed_GM_WM_CSF_ml'] = [float((CTX * x).sum() / 1000) for x in (GM, WM + GL, CSF)]
    json.dump(q, open(f'{d}/QC.json', 'w'), indent=1)
    return q


H = {'right_hippocampus': 0, 'left_hippocampus': 0, 'right_amygdala': 0, 'left_amygdala': 0}
FOCAL = [  # GM-volume loss fractions (study doses; same numbers as v2 table, new metric)
    dict(),
    dict(right_hippocampus=.0394, left_hippocampus=.0394, right_amygdala=.03, left_amygdala=.03, entorhinal=.10, temporal_association=.02, posterior_association=.015, frontal_association=.01),
    dict(right_hippocampus=.0788, left_hippocampus=.0788, right_amygdala=.06, left_amygdala=.06, entorhinal=.15, temporal_association=.05, posterior_association=.04, frontal_association=.025),
    dict(right_hippocampus=.1182, left_hippocampus=.1182, right_amygdala=.09, left_amygdala=.09, entorhinal=.20, temporal_association=.08, posterior_association=.07, frontal_association=.045),
    dict(right_hippocampus=.1576, left_hippocampus=.1576, right_amygdala=.12, left_amygdala=.12, entorhinal=.25, temporal_association=.11, posterior_association=.10, frontal_association=.07),
]
if __name__ == '__main__':
    import os; os.makedirs(OUT, exist_ok=True)
    conds = [(f'F{g}', FOCAL[g], 0.0, 0.0) for g in range(5)]
    conds += [(f'C{int(c*100):02d}', FOCAL[4], c, 0.0) for c in (0.10, 0.15, 0.20)]
    conds += [(f'F4_V{int(v*100)}', FOCAL[4], 0.0, v) for v in (0.25, 0.50)]
    allq = []
    f4scale = None
    for name, tg, c, v in conds:
        t = time.time()
        GM, WM, GL, CSF, frac, qc = build(tg, c, v, scale_init=f4scale if name != 'F4' else None)
        if name == 'F4': f4scale = qc['cortical_scale']
        q = write(name, GM, WM, GL, CSF, frac, qc, dict(targets=tg, ctx_GM_loss_target=c, ventricle_CSF_increase_target=v))
        allq.append(q)
        print(name, 'iters', q['iterations'], 'err', round(q['max_target_error'], 7), 'GM tot', round(q['total_ml']['GM'], 2),
              'CTX GM', round(q['CTX_fixed_GM_WM_CSF_ml'][0], 2), 'vent CSF', round(q['ventricle_plus3mm_CSF_ml'], 2),
              'GM+vox', q['GM_increase_voxels'], 'sumerr', q['sum_error_max'], f'{time.time()-t:.0f}s', flush=True)
    json.dump(allq, open(f'{OUT}/QC_all.json', 'w'), indent=1)
