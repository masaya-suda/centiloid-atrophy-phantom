"""Sensitivity of the patient-derived atrophy patterns to the thinning weight of 'other cortex'.
Main analysis: other = 0.30 (mean of sensorimotor 0.34 and insula 0.24 ratios to posterior association).
Here other = 0.49 (mean of sensorimotor, insula and occipital 0.90) and 0.745 for the halved contrast
(1 - (1 - 0.49)/2). Same operator and settings as run_het.py (definitions copied from it).
Usage: PHANTOM_DIR=<baseline_inputs> python run_other049.py <repo>/revision_R1/heterogeneity <out.json>
"""
import sys
sys.path.insert(0, sys.argv[1])
import json
import time
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
from genhet import GM0, WM0, GLI0, CTX, WC, SUB, sup, lab_ext, build, F4

FOCAL = [dict(),
         dict(right_hippocampus=.0394, left_hippocampus=.0394, right_amygdala=.03, left_amygdala=.03, entorhinal=.10,
              temporal_association=.02, posterior_association=.015, frontal_association=.01),
         dict(right_hippocampus=.0788, left_hippocampus=.0788, right_amygdala=.06, left_amygdala=.06, entorhinal=.15,
              temporal_association=.05, posterior_association=.04, frontal_association=.025),
         dict(right_hippocampus=.1182, left_hippocampus=.1182, right_amygdala=.09, left_amygdala=.09, entorhinal=.20,
              temporal_association=.08, posterior_association=.07, frontal_association=.045),
         F4]


def fw(w):
    a = np.full(GM0.shape, w['other'], np.float32)
    for i, k in [(1, 'ent'), (2, 'temp'), (3, 'post'), (4, 'front')]:
        a[lab_ext == i] = w[k]
    return a


PAT = {'uniform': None,
       'posterior': fw(dict(ent=0, temp=0.40, post=1.0, front=0.26, other=0.30)),
       'posteriorhalf': fw(dict(ent=0, temp=0.70, post=1.0, front=0.63, other=0.65)),
       'concordant': fw(dict(ent=0, temp=0, post=1.0, front=1.0, other=0)),
       'discordant': fw(dict(ent=0, temp=1.0, post=0, front=0, other=1.0))}
cb = WC > 0.01
mtl = np.zeros(GM0.shape, bool)
for k in SUB:
    mtl |= sup[k]
mtl |= (lab_ext == 1)
G = {'front': (lab_ext == 4) & ~cb, 'post': (lab_ext == 3) & ~cb, 'temp': (lab_ext == 2) & ~cb, 'mtl': mtl & ~cb}
G['other'] = ~cb & ~G['front'] & ~G['post'] & ~G['temp'] & ~G['mtl']
sig = 6 / 2.3548
WMb = ndi.gaussian_filter(WM0 + GLI0, sig, mode='constant')


def means(GM):
    out = {}
    for g, m in G.items():
        bl = ndi.gaussian_filter(GM * m, sig, mode='constant')
        out[g] = (float((CTX * bl).sum() / CTX.sum()), float((WC * bl).sum() / WC.sum()))
    bl = ndi.gaussian_filter(GM * cb, sig, mode='constant')
    out['cbl'] = (float((CTX * bl).sum() / CTX.sum()), float((WC * bl).sum() / WC.sum()))
    out['wm'] = (float((CTX * WMb).sum() / CTX.sum()), float((WC * WMb).sum() / WC.sum()))
    out['ctxGM'] = float((CTX * GM).sum() / 1000)
    out['grpGM_inCTX'] = {g: float((CTX * GM * m).sum() / 1000) for g, m in G.items()}
    return out


t = time.time()
GM, q = build(FOCAL[4]); sc4 = q['scale']; print('F4', round(q['ctx_loss'], 4), round(time.time() - t), 's', flush=True)
res = {'F4_check': means(GM)}
PAT2 = {'posterior049': fw(dict(ent=0, temp=0.40, post=1.0, front=0.26, other=0.49)),
        'posteriorhalf049': fw(dict(ent=0, temp=0.70, post=1.0, front=0.63, other=0.745))}
for p, w in PAT2.items():
    for c in (0.10, 0.15, 0.20):
        GM, q = build(F4, c, field_weight=w, scale=sc4)
        res[f'{p}_{int(c * 100)}'] = means(GM)
        print(p, c, round(q['ctx_loss'], 4), round(time.time() - t), 's', flush=True)
json.dump(res, open(sys.argv[2], 'w'))
print('saved', sys.argv[2])
