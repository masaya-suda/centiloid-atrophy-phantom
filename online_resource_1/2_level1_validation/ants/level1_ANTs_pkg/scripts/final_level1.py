import sys, os, csv, json, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + '/..')
from nii import load
U = '<INPUT>/masks/standard_centiloid/'
CTX = load(U + 'voi_ctx_2mm.nii')[0] > 0.5; WC = load(U + 'voi_WhlCbl_2mm.nii')[0] > 0.5
pub = {r['subject']: (float(r['SUVR_WC_published']), float(r['CL_published'])) for r in csv.DictReader(open(H + '/../level1/published_WC.csv'))}
def s(f):
    p = np.squeeze(load(f)[0]); return float(p[CTX].mean() / p[WC].mean())
rows = []
for sid in pub:
    d = f'{H}/out_all/{sid}'
    rows.append(dict(subject=sid, group=sid[:2], SUVR_published=pub[sid][0], CL_published=pub[sid][1],
                     SUVR_ANTs=round(s(d + '/pet_mni.nii.gz'), 4), SUVR_ANTs_firstpass=round(s(d + '/pet_mni_v1.nii.gz'), 4)))
def crit(key):
    S = np.array([r[key] for r in rows]); P = np.array([r['SUVR_published'] for r in rows]); CP = np.array([r['CL_published'] for r in rows])
    g = np.array([r['group'] for r in rows]); cl = 100 * (S - 1.009) / 1.067
    b, a = np.polyfit(CP, cl, 1); r2 = np.corrcoef(CP, cl)[0, 1] ** 2
    yc, ad = S[g == 'YC'].mean(), S[g == 'AD'].mean()
    bs, as_ = np.polyfit(P, S, 1)
    own = 100 * (S - yc) / (ad - yc); bo, ao = np.polyfit(CP, own, 1); r2o = np.corrcoef(CP, own)[0, 1] ** 2
    return dict(n=len(S), YC_mean=round(yc, 4), YC_sd=round(S[g == 'YC'].std(ddof=1), 4), YC_pct=round(100 * (yc / 1.009 - 1), 2),
                AD_mean=round(ad, 4), AD_sd=round(S[g == 'AD'].std(ddof=1), 4), AD_pct=round(100 * (ad / 2.076 - 1), 2),
                CL_slope=round(b, 4), CL_intercept=round(a, 2), CL_R2=round(r2, 4),
                PASS=dict(YC=bool(abs(yc / 1.009 - 1) <= .02), AD=bool(abs(ad / 2.076 - 1) <= .02), slope=bool(.98 <= b <= 1.02), intercept=bool(-2 <= a <= 2), R2=bool(r2 > .98)),
                SUVR_vs_std=dict(slope=round(bs, 4), intercept=round(as_, 4)),
                pipeline_specific_PiB_CL=f'CL = 100 x (SUVR - {yc:.4f}) / {ad - yc:.4f}',
                own_eq_vs_published=dict(slope=round(bo, 4), intercept=round(ao, 2), R2=round(r2o, 4), YC_CL_sd=round(own[g == 'YC'].std(ddof=1), 2)),
                max_abs_pct_diff=round(float(np.max(np.abs(S / P - 1)) * 100), 1))
out = {'final_brain_masked_rigid': crit('SUVR_ANTs'), 'first_pass_rigid': crit('SUVR_ANTs_firstpass')}
for r in rows: r['CL_ANTs_standard_eq'] = round(100 * (r['SUVR_ANTs'] - 1.009) / 1.067, 2)
with open(H + '/level1_ANTs_results.csv', 'w') as fh:
    w = csv.DictWriter(fh, fieldnames=rows[0]); w.writeheader(); w.writerows(rows)
json.dump(out, open(H + '/level1_ANTs_summary.json', 'w'), indent=1); print(json.dumps(out, indent=1))
