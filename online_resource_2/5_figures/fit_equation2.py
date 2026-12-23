"""Equation 2 of the manuscript: slope(CL) = -k (CL - CL*), CL* = a s* + b.
Fits k and s* jointly over all tracers and CL levels for each anatomy, FWHM and cW,
from multi_anatomy_slopes.csv (Online Resource 2). Usage: python fit_equation2.py multi_anatomy_slopes.csv"""
import sys, csv, numpy as np
EQ = {'flutemetamol': (121.42, -121.16), 'PiB': (93.72, -94.56), 'florbetaben': (153.4, -154.9), 'florbetapir': (175.56, -182.64)}
rows = list(csv.DictReader(open(sys.argv[1])))
print('anatomy,FWHM,cW,k,s_star,CLstar_PiB,CLstar_flutemetamol,CLstar_florbetaben,CLstar_florbetapir,max_abs_error_CL_per_pct')
for col in ['v3', 's04', 's05', 's06', 's18', 'mean5']:
    for fw in ['4', '6', '8']:
        for cw in ['1.5', '2.0', '2.5']:
            X, Y, A = [], [], []
            for r in rows:
                if r['FWHM'] == fw and r['cW'] == cw:
                    a, b = EQ[r['tracer']]; X.append((float(r['CL']) - b) / a); Y.append(float(r[col]) / a); A.append(a)
            X, Y, A = map(np.array, (X, Y, A)); p = np.polyfit(X, Y, 1); k, s = -p[0], -p[1] / p[0]
            err = np.max(np.abs((np.polyval(p, X) - Y) * A))
            cs = [a * s + b for a, b in (EQ['PiB'], EQ['flutemetamol'], EQ['florbetaben'], EQ['florbetapir'])]
            print(f"{'baseline' if col == 'v3' else col},{fw},{cw},{k:.5f},{s:.3f}," + ','.join(f'{c:.1f}' for c in cs) + f',{err:.4f}')
