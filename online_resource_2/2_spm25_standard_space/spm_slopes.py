"""dCL per 1% CTX GM loss in SPM25 standard space from phantom_SPM25_components.csv (cT solved on the SPM F0 SUVR,
published equations, no calibration) - same definition as the baseline SPM25_standard result.
Usage: spm_slopes.py name:components.csv:native_components.json ..."""
import sys, csv, json, numpy as np
TR = {'flutemetamol': (121.42, -121.16), 'PiB': (100/1.067, -100*1.009/1.067), 'florbetaben': (153.4, -154.9), 'florbetapir': (175.56, -182.64)}
out = {}
for arg in sys.argv[1:]:
    name, comp, nat = arg.split(':')
    C = {}
    for r in csv.DictReader(open(comp)):
        C[(r['condition'], int(r['FWHM']), r['component'])] = (float(r['CTX_mean']), float(r['WC_mean']))
    N = json.load(open(nat)); loss = {n: 100*(1-N[n]['CTX_GM_ml']/N['F0']['CTX_GM_ml']) for n in N}
    conds = sorted({k[0] for k in C}); assert len(conds) == 10, (name, conds)
    def s(n, f, cT, cW):
        g = lambda i: cT*C[(n, f, 'cer')][i] + C[(n, f, 'cbl')][i] + cW*C[(n, f, 'wm')][i]
        return g(0)/g(1)
    res = {}
    for tr, (a, b) in TR.items():
        for f in [4, 6, 8]:
            for cW in [1.5, 2.0, 2.5]:
                for CL in [0, 25, 100]:
                    t = (CL-b)/a; lo, hi = 0, 40
                    for _ in range(80):
                        x = (lo+hi)/2
                        if s('F0', f, x, cW) < t: lo = x
                        else: hi = x
                    s0 = s('F0', f, x, cW); cs = [n for n in conds if n != 'F0' and not n.startswith('F4_V')]
                    X = [loss[n] for n in cs]; Y = [a*(s(n, f, x, cW)-s0) for n in cs]; p = np.polyfit(X, Y, 1)
                    res[f'{tr}|{f}|{cW}|{CL}'] = dict(slope=round(p[0], 4), R2=round(np.corrcoef(X, Y)[0, 1]**2, 4),
                                                     C20=round(a*(s('C20', f, x, cW)-s0), 3), cT=round(x, 4))
    out[name] = res
json.dump(out, open('spm_slopes_all.json', 'w'), indent=1)
for k in ['flutemetamol|6|2.0|0', 'flutemetamol|6|2.0|25', 'flutemetamol|6|2.0|100', 'PiB|6|2.0|100', 'florbetaben|6|2.0|100', 'florbetapir|6|2.0|100']:
    print(k, [(n, out[n][k]['slope'], out[n][k]['R2'], out[n][k]['C20']) for n in out])
