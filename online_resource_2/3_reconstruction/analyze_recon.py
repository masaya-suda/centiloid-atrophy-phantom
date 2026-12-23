import json, sys, numpy as np, csv
R = json.load(open(sys.argv[1])); res = R['res']; loss = R['loss']; A = 121.42
conds = ['F0', 'F2', 'F4', 'C10', 'C15', 'C20']
x = np.array([loss[c] for c in conds])
# native fixed-VOI reference (FWHM 6, 1-mm grid) from the main analysis
native = {25: -0.7084, 100: -1.454}
rows = []
for CL in (25, 100):
    for p in ['blur_only', 'OSEM_noPSF_4it12s_pf4', 'OSEM_PSF_8it12s']:
        s = {c: np.array(res[f'{c}|{CL}|{p}']) for c in conds}
        y0 = np.array([A * (s[c][0] - s['F0'][0]) for c in conds])          # noise-free
        b0 = np.polyfit(x, y0, 1)[0]; r2 = np.corrcoef(x, y0)[0, 1] ** 2
        c20 = y0[-1]
        if len(s['F0']) > 1:
            n = len(s['F0']) - 1
            sl = [np.polyfit(x, [A * (s[c][k] - s['F0'][k]) for c in conds], 1)[0] for k in range(1, n + 1)]
            cln = A * np.std(s['F0'][1:], ddof=1)
            msl, ssl = float(np.mean(sl)), float(np.std(sl, ddof=1))
            c20n = [A * (s['C20'][k] - s['F0'][k]) for k in range(1, n + 1)]
            mc20, sc20 = float(np.mean(c20n)), float(np.std(c20n, ddof=1))
            cl0 = A * s['F0'][0] - 121.16
        else:
            msl = ssl = cln = mc20 = sc20 = float('nan'); cl0 = A * s['F0'][0] - 121.16
        rows.append(dict(CL=CL, protocol=p, F0_CL_noisefree=round(cl0, 1), slope_noisefree=round(b0, 3), R2=round(r2, 4),
                         C20_noisefree=round(c20, 2), slope_noisy_mean=round(msl, 3), slope_noisy_sd=round(ssl, 3),
                         C20_noisy_mean=round(mc20, 2), C20_noisy_sd=round(sc20, 2), CL_noise_sd_F0=round(cln, 2),
                         native_1mm_fwhm6=native[CL]))
w = csv.DictWriter(open(sys.argv[2], 'w', newline=''), fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
print('loss', {k: round(v, 2) for k, v in loss.items()})
