"""Sensitivity of the heterogeneity slopes to the uptake weight of 'other cortex'.
The weight is varied over the range of the regions grouped as other cortex in the clinical
table (occipital 0.42 to insula / middle cingulate 0.79; main analysis 0.55).
Input : revision_R1/results/het_components.json
Output: revision_R1/results/heterogeneity_other_weight_sensitivity.csv
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd

RES = Path(__file__).resolve().parents[1] / 'results'
R = json.load(open(RES / 'het_components.json'))['res']
a, b, cW = 121.42, -121.16, 2.0
GR = ['front', 'post', 'temp', 'mtl', 'other']


def suvr(n, c0, S, u):
    r = R[n]
    return ((sum((c0 + S * u[g]) * r[g][0] for g in GR) + r['cbl'][0] + cW * r['wm'][0])
            / (sum((c0 + S * u[g]) * r[g][1] for g in GR) + r['cbl'][1] + cW * r['wm'][1]))


def solve(f, t, lo=0.0, hi=50.0):
    for _ in range(100):
        x = (lo + hi) / 2
        lo, hi = (x, hi) if f(x) < t else (lo, x)
    return x


U1 = {g: 1.0 for g in GR}
c0 = solve(lambda c: suvr('F0', c, 0, U1), (0 - b) / a)
loss = lambda n: 100 * (1 - R[n]['ctxGM'] / R['F0']['ctxGM'])


def slope(u, pat, cl):
    S = solve(lambda s: suvr('F0', c0, s, u), (cl - b) / a)
    ns = ['F1', 'F2', 'F3', 'F4'] + [f'{pat}_{c}' for c in (10, 15, 20)]
    return np.polyfit([loss(n) for n in ns], [a * (suvr(n, c0, S, u) - suvr('F0', c0, S, u)) for n in ns], 1)[0]


rows = []
for cl in (25, 100):
    ref = slope(U1, 'uniform', cl)
    for other in (0.42, 0.55, 0.79):
        u = {'front': 0.93, 'post': 0.92, 'temp': 0.78, 'mtl': 0.23, 'other': other}
        for pat in ['uniform', 'posterior', 'posteriorhalf', 'concordant', 'discordant']:
            s = slope(u, pat, cl)
            rows.append(dict(CL=cl, other_weight=other, pattern=pat, slope=s, pct_vs_uniform=100 * (s / ref - 1)))
T = pd.DataFrame(rows)
print(T.pivot_table(index=['CL', 'pattern'], columns='other_weight', values='pct_vs_uniform').round(1))
T.round(4).to_csv(RES / 'heterogeneity_other_weight_sensitivity.csv', index=False)
