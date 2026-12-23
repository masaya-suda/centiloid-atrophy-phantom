"""Generate F1-F4 and the five atrophy patterns at 10/15/20% GM loss within CTX, and write the
blurred (FWHM 6 mm) regional component means to ../results/het_components.json.
Patterns (medial temporal doses fixed at F4):
  uniform        CTX-wide field as in C10-C20
  posterior      patient-derived thinning weights: posterior 1.0, temporal 0.40, frontal 0.26, other 0.30
  posteriorhalf  regional contrast halved:          posterior 1.0, temporal 0.70, frontal 0.63, other 0.65
  concordant     posterior association and frontal only (high-uptake regions)
  discordant     temporal association and other cortex only (lower-uptake regions)
Run time: about 1-2 h on one CPU core.
"""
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


res, qc = {}, {}
t = time.time()
res['F0'] = means(GM0)
sc4 = None
for g in (1, 2, 3, 4):
    GM, q = build(FOCAL[g]); res[f'F{g}'] = means(GM); qc[f'F{g}'] = q
    if g == 4:
        sc4 = q['scale']
    print(f'F{g}', round(q['ctx_loss'], 4), round(time.time() - t), 's', flush=True)
for p, w in PAT.items():
    for c in (0.10, 0.15, 0.20):
        GM, q = build(F4, c, field_weight=w, scale=sc4)
        n = f'{p}_{int(c * 100)}'
        res[n] = means(GM); qc[n] = dict(ctx_r=float(q['ctx_r']), ctx_loss=q['ctx_loss'])
        print(n, round(q['ctx_loss'], 4), round(time.time() - t), 's', flush=True)
qc = {k: {kk: (vv if not isinstance(vv, dict) else {a: float(b) for a, b in vv.items()}) for kk, vv in v.items()}
      for k, v in qc.items()}
out = Path(__file__).resolve().parents[1] / 'results' / 'het_components.json'
json.dump(dict(res=res, qc=qc), open(out, 'w'))
print('saved', out)
