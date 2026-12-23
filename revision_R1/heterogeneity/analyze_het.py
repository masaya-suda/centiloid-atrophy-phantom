"""Slopes of flutemetamol CL vs GM loss within CTX under heterogeneous uptake and atrophy.
Cortical GM concentration of group r = c0 + S * u_r; c0 is solved for 0 CL with uniform uptake,
S so that the baseline CTX SUVR matches each target CL. FWHM 6 mm, c_W = 2.0, WC reference.

Input  : revision_R1/results/het_components.json (from run_het.py; included)
Outputs: revision_R1/results/heterogeneity_slopes.csv, heterogeneity_regional_GM_loss.csv
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd

RES = Path(__file__).resolve().parents[1] / 'results'
R = json.load(open(RES / 'het_components.json'))['res']
a, b = 121.42, -121.16
cW = 2.0
GR = ['front', 'post', 'temp', 'mtl', 'other']
# Regional amyloid-specific uptake relative to precuneus/posterior cingulate, from the clinical
# 90-min cohort (clinical/regional_uptake_90min.py; group-level values in clinical/).
U_PAT = {'front': 0.93, 'post': 0.92, 'temp': 0.78, 'mtl': 0.23, 'other': 0.55}
U_UNI = {g: 1.0 for g in GR}
PATTERNS = ['uniform', 'posterior', 'posteriorhalf', 'concordant', 'discordant']


def suvr(n, c0, S, u):
    r = R[n]
    num = sum((c0 + S * u[g]) * r[g][0] for g in GR) + r['cbl'][0] + cW * r['wm'][0]
    den = sum((c0 + S * u[g]) * r[g][1] for g in GR) + r['cbl'][1] + cW * r['wm'][1]
    return num / den


def solve(f, t, lo=0.0, hi=50.0):
    for _ in range(100):
        x = (lo + hi) / 2
        lo, hi = (x, hi) if f(x) < t else (lo, x)
    return x


c0 = solve(lambda c: suvr('F0', c, 0, U_UNI), (0 - b) / a)
print('c0 =', round(c0, 4))
loss = lambda n: 100 * (1 - R[n]['ctxGM'] / R['F0']['ctxGM'])
rows = []
for uname, u in [('uniform', U_UNI), ('patient', U_PAT)]:
    for cl in (25, 100):
        S = solve(lambda s: suvr('F0', c0, s, u), (cl - b) / a)
        cT = {g: c0 + S * u[g] for g in GR}
        for pat in PATTERNS:
            ns = ['F1', 'F2', 'F3', 'F4'] + [f'{pat}_{c}' for c in (10, 15, 20)]
            x = np.array([loss(n) for n in ns])
            y = np.array([a * (suvr(n, c0, S, u) - suvr('F0', c0, S, u)) for n in ns])
            xw = np.array([100 * (1 - sum(cT[g] * R[n]['grpGM_inCTX'][g] for g in GR)
                                  / sum(cT[g] * R['F0']['grpGM_inCTX'][g] for g in GR)) for n in ns])
            rows.append(dict(uptake=uname, CL=cl, pattern=pat, slope=np.polyfit(x, y, 1)[0], C20=y[-1],
                             slope_vs_weighted_loss=np.polyfit(xw, y, 1)[0]))
T = pd.DataFrame(rows)
for cl in (25, 100):
    ref = T[(T.uptake == 'uniform') & (T.pattern == 'uniform') & (T.CL == cl)].slope.iloc[0]
    T.loc[T.CL == cl, 'pct_vs_ref'] = 100 * (T.loc[T.CL == cl, 'slope'] / ref - 1)
GL = pd.DataFrame([dict(pattern=p, ctx_loss=c,
                        **{g: round(100 * (1 - R[f'{p}_{c}']['grpGM_inCTX'][g] / R['F0']['grpGM_inCTX'][g]), 1)
                           for g in ['front', 'post', 'temp', 'other']})
                   for p in PATTERNS for c in (10, 15, 20)])
print(T.round(3).to_string(index=False))
print(GL.to_string(index=False))
T.round(4).to_csv(RES / 'heterogeneity_slopes.csv', index=False)
GL.to_csv(RES / 'heterogeneity_regional_GM_loss.csv', index=False)
