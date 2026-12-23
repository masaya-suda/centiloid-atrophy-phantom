"""R2-4 (reference region): CL change when cerebellar GM inside the whole-cerebellum reference
is reduced by 5% or 10% (uniform within-voxel replacement), at baseline (F0) for each anatomy.

Inputs : online_resource_1/1_phantom_model/results/pet_component_means.json
         online_resource_2/1_multi_anatomy/native_components_s*.json
Output : revision_R1/results/cerebellar_GM_loss.csv
"""
import json
import pandas as pd
from _paths import BASE_RESULTS, MULTI, OUT, TRACERS

P = json.load(open(BASE_RESULTS / 'pet_component_means.json'))


def comp(an, f):
    if an == 'Baseline':
        g = lambda v: tuple(P['v3_F0'][f'{f}|1mm|{v}'][c] for c in ('cer', 'cbl', 'wm'))
    else:
        R = json.load(open(MULTI / f'native_components_{an.lower()}.json'))['F0']
        g = lambda v: (R[f'{f}|cer|{v}'], R[f'{f}|cbl|{v}'], R[f'{f}|wm|{v}'])
    return g('CTX'), g('WC')


out = {}
for an in ['Baseline', 'S04', 'S05', 'S06', 'S18']:
    for f in (4, 6, 8):
        for cw in (1.5, 2.0, 2.5):
            C, W = comp(an, f)
            s = lambda ct, k: (ct * C[0] + k * C[1] + cw * C[2]) / (ct * W[0] + k * W[1] + cw * W[2])
            for tracer, (a, b) in TRACERS.items():
                for cl in (0, 25, 100):
                    t = (cl - b) / a; lo, hi = 0.0, 40.0
                    for _ in range(100):
                        x = (lo + hi) / 2; lo, hi = (x, hi) if s(x, 1) < t else (lo, x)
                    for loss in (5, 10):
                        out[(an, f, cw, tracer, cl, loss)] = a * (s(x, 1 - loss / 100) - s(x, 1))
D = pd.Series(out).rename_axis(['anatomy', 'FWHM', 'cW', 'tracer', 'CL', 'loss']).reset_index(name='dCL')
OUT.mkdir(exist_ok=True)
D.to_csv(OUT / 'cerebellar_GM_loss.csv', index=False)
m = D[(D.FWHM == 6) & (D.cW == 2.0) & (D.tracer == 'flutemetamol')]
print(m.pivot_table(index=['CL', 'loss'], columns='anatomy', values='dCL').round(2))
