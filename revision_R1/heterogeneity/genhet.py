"""Rebuilt tissue-replacement operator used for the regional-heterogeneity simulations (R2-4).

It reproduces the F1-F4 and C10-C20 operators of online_resource_1/1_phantom_model/scripts/gen_v3.py
on the baseline phantom, with one addition: the CTX-wide thinning field can be weighted by
cortical group, so that the same GM loss within CTX can be concentrated in different regions.
Differences from gen_v3.py: the background class is not available in the inputs below, so the
outer column boundary uses CSF >= 0.3 only. F4 and C20 rebuilt this way differ from the
published phantoms by < 0.13 mL of GM over the whole brain; every heterogeneity condition,
including the uniform reference, was regenerated with this same operator.

Inputs (set PHANTOM_DIR; not distributed, regenerate with online_resource_1 scripts):
  F0/GM_fraction.nii.gz, F0/WM_fraction.nii.gz, F0/CSF_fraction.nii.gz, F0/glial_fraction.nii.gz,
  F0/material_GM/<region>_GM_fraction.nii.gz (8 regional atlas supports),
  ventricle_mask_baseline.npy, CTX_native_weight.nii.gz, WC_native_weight.nii.gz
"""
import os
import sys
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'online_resource_1' / '1_phantom_model' / 'scripts'))
from nii import load  # noqa: E402

PH = Path(os.environ.get('PHANTOM_DIR', 'model_v3'))
GM0, A, _ = load(PH / 'F0' / 'GM_fraction.nii.gz')
WM0 = load(PH / 'F0' / 'WM_fraction.nii.gz')[0]
CSF0 = load(PH / 'F0' / 'CSF_fraction.nii.gz')[0]
GLI0 = load(PH / 'F0' / 'glial_fraction.nii.gz')[0]
CTX = load(PH / 'CTX_native_weight.nii.gz')[0]
WC = load(PH / 'WC_native_weight.nii.gz')[0]
vent = np.load(PH / 'ventricle_mask_baseline.npy')

REGS = ['right_hippocampus', 'left_hippocampus', 'right_amygdala', 'left_amygdala',
        'entorhinal', 'temporal_association', 'posterior_association', 'frontal_association']
mats0 = {k: load(PH / 'F0' / 'material_GM' / f'{k}_GM_fraction.nii.gz')[0] for k in REGS}
CORT = ['entorhinal', 'temporal_association', 'posterior_association', 'frontal_association']
SUB = REGS[:4]
sup = {k: mats0[k] > 1e-6 for k in REGS}
h = 1.0
WMx = WM0 + GLI0
dw = ndi.distance_transform_edt(WMx < 0.5)
ridge = (GM0 >= 0.5) & (dw >= 1.5) & (dw >= ndi.maximum_filter(dw, size=3) - 1e-6)
outer = (CSF0 >= 0.3) | ridge
dc = ndi.distance_transform_edt(~outer)
t_loc = np.clip(dw + dc, 0.5, 8.0)
_cs = CSF0 >= 0.3
_l, _n = ndi.label(_cs)
_sz = ndi.sum(_cs, _l, range(1, _n + 1))
csf_conn = np.isin(_l, 1 + np.flatnonzero(_sz >= 200))
d_csf = ndi.distance_transform_edt(~csf_conn)
protect = ndi.binary_dilation(WC > 0.01, iterations=4)
subc_any = np.zeros(GM0.shape, bool)
for k in SUB:
    subc_any |= sup[k]
lab = np.zeros(GM0.shape, np.int8)
for i, k in enumerate(CORT, 1):
    lab[sup[k]] = i
dist, (ix, iy, iz) = ndi.distance_transform_edt(lab == 0, return_indices=True)
lab_ext = np.where((lab == 0) & (dist <= 2.0) & (GM0 > 0.05) & ~subc_any, lab[ix, iy, iz], lab)
lab_ext[protect | subc_any] = 0          # 1 entorhinal, 2 temporal, 3 posterior, 4 frontal, 0 other
cortical_candidate = (GM0 > 0.01) & ~protect & ~subc_any & ~vent
ext_csf = (CSF0 >= 0.3) & ~vent
near_ext = ndi.distance_transform_edt(~ext_csf) <= 5.0
ctx_field = np.clip(ndi.gaussian_filter(CTX, 2.0) / 0.5, 0, 1) * (cortical_candidate & near_ext)
base_ml = {k: mats0[k].sum() / 1000 for k in REGS}


def wthin(r):
    w = np.clip((dw - (1.0 - r) * t_loc) / h, 0, 1)
    w[r <= 0] = 0
    return w


def build(targets, ctx_target=0.0, field_weight=None, scale=None):
    """Return (GM fraction, info). field_weight: per-voxel weight of the CTX-wide field (None = uniform)."""
    wsub = np.zeros(GM0.shape, np.float32)
    for k in SUB:
        tk = targets.get(k, 0.0)
        if tk <= 0:
            continue
        lo, hi = -1.0, 15.0
        for _ in range(60):
            dl = 0.5 * (lo + hi)
            wk = np.where(sup[k], np.clip((dl - d_csf) / h, 0, 1), 0.0)
            if (mats0[k] * wk).sum() / 1000 / base_ml[k] < tk:
                lo = dl
            else:
                hi = dl
        wsub = np.maximum(wsub, wk)
    if scale is None:
        scale = {}
        for i, k in enumerate(CORT, 1):
            tk = targets.get(k, 0.0)
            if tk <= 0:
                scale[k] = 0.0
                continue
            lo, hi = 0.0, 0.95
            dom = lab_ext == i
            for _ in range(50):
                sc = 0.5 * (lo + hi)
                w1 = np.where(dom & cortical_candidate, np.clip((dw - (1 - sc) * t_loc) / h, 0, 1), 0)
                if (mats0[k] * w1).sum() / 1000 / base_ml[k] < tk:
                    lo = sc
                else:
                    hi = sc
            scale[k] = sc
    r0 = np.zeros(GM0.shape, np.float32)
    for i, k in enumerate(CORT, 1):
        r0[lab_ext == i] = scale[k]
    fw = ctx_field if field_weight is None else ctx_field * field_weight

    def wtot(cr):
        r = np.maximum(r0, np.minimum(cr * fw, 0.95))
        r[~cortical_candidate] = 0
        return np.maximum(wthin(r), wsub)
    cr = 0.0
    if ctx_target > 0:
        g0 = (CTX * GM0).sum()
        lo, hi = 0.0, (0.95 / max(fw.max(), 1e-6)) * 3
        for _ in range(45):
            cr = 0.5 * (lo + hi)
            if 1 - (CTX * GM0 * (1 - wtot(cr))).sum() / g0 < ctx_target:
                lo = cr
            else:
                hi = cr
    GM = GM0 * (1 - wtot(cr))
    return GM, dict(scale=scale, ctx_r=cr, ctx_loss=float(1 - (CTX * GM).sum() / (CTX * GM0).sum()))


F4 = dict(right_hippocampus=.1576, left_hippocampus=.1576, right_amygdala=.12, left_amygdala=.12,
          entorhinal=.25, temporal_association=.11, posterior_association=.10, frontal_association=.07)
