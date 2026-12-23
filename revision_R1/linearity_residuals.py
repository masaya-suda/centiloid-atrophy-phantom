"""R1-8 and R1-2: residual diagnostics of the linear CL-vs-GM-loss fits (all anatomies, FWHM 4/6/8 mm,
c_W 1.5/2.0/2.5, four tracers, 0/25/100 CL), and the relation of the 100-CL flutemetamol slope to
CTX volume, intracranial volume (GM+WM+CSF) and the WM fraction of CTX (n = 5, descriptive).

Inputs : online_resource_1/1_phantom_model/results/{pet_component_means.json, QC_all.json}
         online_resource_2/1_multi_anatomy/{native_components_s*.json, QC_all_s*.json, slopes_all.json}
         online_resource_2/4_atlas_qc/atlas_qc_metrics.json
Output : revision_R1/results/linearity_residuals.csv
"""
import json
import numpy as np
import pandas as pd
from scipy import stats
from _paths import BASE_RESULTS, MULTI, ATLAS_QC, OUT, TRACERS

FIT = ['F1', 'F2', 'F3', 'F4', 'C10', 'C15', 'C20']
NEW = ['s04', 's05', 's06', 's18']


def bisect(f, target, lo=0.0, hi=40.0, n=100):
    for _ in range(n):
        x = (lo + hi) / 2
        lo, hi = (x, hi) if f(x) < target else (lo, x)
    return x


def components_new(an):
    R = json.load(open(MULTI / f'native_components_{an}.json'))
    comp = {n: {f: {v: (R[n][f'{f}|cer|{v}'], R[n][f'{f}|cbl|{v}'], R[n][f'{f}|wm|{v}']) for v in ('CTX', 'WC')}
                for f in (4, 6, 8)} for n in R}
    return comp, {n: R[n]['CTX_GM_ml'] for n in R}


P = json.load(open(BASE_RESULTS / 'pet_component_means.json'))
qd = {x['name']: x for x in json.load(open(BASE_RESULTS / 'QC_all.json'))}
base = {n: {f: {v: tuple(P['v3_' + n][f'{f}|1mm|{v}'][c] for c in ('cer', 'cbl', 'wm')) for v in ('CTX', 'WC')}
            for f in (4, 6, 8)} for n in ['F0'] + FIT}
gm_base = {n: qd[n]['CTX_fixed_GM_WM_CSF_ml'][0] for n in ['F0'] + FIT}
ANAT = {'Baseline': (base, gm_base), **{an.upper(): components_new(an) for an in NEW}}

rows = []
for an, (C, G) in ANAT.items():
    loss = np.array([100 * (1 - G[n] / G['F0']) for n in FIT])
    for f in (4, 6, 8):
        for cw in (1.5, 2.0, 2.5):
            def suvr(n, ct):
                c = C[n][f]
                return (ct * c['CTX'][0] + c['CTX'][1] + cw * c['CTX'][2]) / (ct * c['WC'][0] + c['WC'][1] + cw * c['WC'][2])
            for tracer, (a, b) in TRACERS.items():
                for cl in (0, 25, 100):
                    ct = bisect(lambda x: suvr('F0', x), (cl - b) / a)
                    y = np.array([a * (suvr(n, ct) - suvr('F0', ct)) for n in FIT])
                    p1 = np.polyfit(loss, y, 1); res = y - np.polyval(p1, loss)
                    p2 = np.polyfit(loss, y, 2); xs = np.linspace(0, 20, 201)
                    rows.append(dict(anatomy=an, FWHM=f, cW=cw, tracer=tracer, CL=cl, slope=p1[0], intercept=p1[1],
                                     max_abs_resid=np.abs(res).max(), resid_at=FIT[int(np.abs(res).argmax())],
                                     C20=y[-1], quad_coef=p2[0],
                                     max_quad_minus_lin=np.abs(np.polyval(p2, xs) - np.polyval(p1, xs)).max(),
                                     r2=1 - (res ** 2).sum() / ((y - y.mean()) ** 2).sum()))
D = pd.DataFrame(rows)

# consistency with the published slopes
nat = json.load(open(MULTI / 'slopes_all.json'))
m = D[(D.FWHM == 6) & (D.cW == 2.0)]
diff = max(abs(r.slope - nat['../v3' if r.anatomy == 'Baseline' else r.anatomy.lower()]
               [f'{r.tracer}|{r.FWHM}|{r.cW}|{r.CL}']['slope']) for r in m.itertuples())
print('max |slope - published slope| :', diff)
print('max |residual| (CL), all settings :', round(D.max_abs_resid.max(), 3))
print('max |residual| (CL), FWHM 6, c_W 2.0, flutemetamol :',
      round(m[m.tracer == 'flutemetamol'].max_abs_resid.max(), 3))
print('max |residual| / |C20| (%), all settings :', round((D.max_abs_resid / D.C20.abs()).replace(np.inf, np.nan).max() * 100, 2))
print('sign of quadratic term :', np.sign(D.quad_coef).value_counts().to_dict(),
      ' max |quadratic - linear| over 0-20% :', round(D.max_quad_minus_lin.max(), 3))
print('min R2 :', round(D.r2.min(), 4))
OUT.mkdir(exist_ok=True)
D.to_csv(OUT / 'linearity_residuals.csv', index=False)

# head size / CTX volume (flutemetamol, FWHM 6, c_W 2.0)
a = json.load(open(ATLAS_QC / 'atlas_qc_metrics.json'))
key = {'Baseline': 'ref', **{an.upper(): an for an in NEW}}
ctx = {k: a[v]['CTX']['mL'] for k, v in key.items()}
wmfrac = {k: a[v]['CTX']['WM'] for k, v in key.items()}
t = qd['F0']['total_ml']; icv = {'Baseline': t['GM'] + t['WM'] + t['CSF']}
for an in NEW:
    t = [x for x in json.load(open(MULTI / f'QC_all_{an}.json')) if x['name'] == 'F0'][0]['total_ml']
    icv[an.upper()] = sum(t.get(k, 0) for k in ('GM', 'WM', 'CSF'))
f = m[m.tracer == 'flutemetamol']
print('CTX mL', {k: round(v, 1) for k, v in ctx.items()}); print('ICV mL', {k: round(v, 1) for k, v in icv.items()})
for cl in (0, 25, 100):
    s = f[f.CL == cl].set_index('anatomy').slope
    for name, v in [('CTX volume', ctx), ('ICV', icv), ('WM fraction of CTX', wmfrac)]:
        r = stats.pearsonr([v[k] for k in s.index], s.values)[0]
        print(f'  {cl:>3} CL slope vs {name}: r = {r:.2f}')
