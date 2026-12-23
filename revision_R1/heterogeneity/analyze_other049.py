"""Slopes for the patient-derived patterns with the 'other cortex' thinning weight 0.49 vs 0.30.
Same model as analyze_het.py (FWHM 6 mm, c_W = 2.0, flutemetamol, patient-derived uptake).
Usage: python analyze_other049.py <repo>/revision_R1/results/het_components.json <het_components_other049.json>
"""
import sys, json
import numpy as np
R = json.load(open(sys.argv[1]))['res']
N = json.load(open(sys.argv[2]))
print('F4 rebuild matches original:', max(abs(N['F4_check']['ctxGM'] - R['F4']['ctxGM']), 0))
R.update({k: v for k, v in N.items() if k != 'F4_check'})
a, b, cW = 121.42, -121.16, 2.0
GR = ['front', 'post', 'temp', 'mtl', 'other']
U_PAT = {'front': 0.93, 'post': 0.92, 'temp': 0.78, 'mtl': 0.23, 'other': 0.55}
U_UNI = {g: 1.0 for g in GR}
def suvr(n, c0, S, u):
    r = R[n]
    return ((sum((c0 + S * u[g]) * r[g][0] for g in GR) + r['cbl'][0] + cW * r['wm'][0]) /
            (sum((c0 + S * u[g]) * r[g][1] for g in GR) + r['cbl'][1] + cW * r['wm'][1]))
def solve(f, t, lo=0.0, hi=50.0):
    for _ in range(100):
        x = (lo + hi) / 2; lo, hi = (x, hi) if f(x) < t else (lo, x)
    return x
c0 = solve(lambda c: suvr('F0', c, 0, U_UNI), (0 - b) / a)
loss = lambda n: 100 * (1 - R[n]['ctxGM'] / R['F0']['ctxGM'])
print('pattern            CL   slope   vs uniform-uniform (%)')
for cl in (25, 100):
    Su = solve(lambda s: suvr('F0', c0, s, U_UNI), (cl - b) / a)
    def slope(pat, u, S):
        ns = ['F1', 'F2', 'F3', 'F4'] + [f'{pat}_{c}' for c in (10, 15, 20)]
        return np.polyfit([loss(n) for n in ns], [a * (suvr(n, c0, S, u) - suvr('F0', c0, S, u)) for n in ns], 1)[0]
    ref = slope('uniform', U_UNI, Su)
    S = solve(lambda s: suvr('F0', c0, s, U_PAT), (cl - b) / a)
    for pat in ('posterior', 'posterior049', 'posteriorhalf', 'posteriorhalf049'):
        sl = slope(pat, U_PAT, S); print(f'{pat:18s} {cl:3d} {sl:7.4f} {100*(sl/ref-1):+6.2f}')
for p in ('posterior', 'posterior049'):
    print(p, 'regional GM loss at 20% (front/post/temp/other):',
          [round(100 * (1 - R[f'{p}_20']['grpGM_inCTX'][g] / R['F0']['grpGM_inCTX'][g]), 1) for g in ('front', 'post', 'temp', 'other')])
