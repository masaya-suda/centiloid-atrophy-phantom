"""Phantom CL bias through the ANTs standard-space pipeline, Centiloid-calibrated with the GAAIN Level-1 regression
(SUVR_ANTs = k*SUVR_std + c, first-pass pipeline). F0 is anchored so that its ANTs SUVR equals k*SUVR_std(target CL)+c;
dCL = a_tracer * dSUVR_ANTs / k."""
import json, csv, numpy as np
L = json.load(open('ants/level1_ANTs_summary.json'))['first_pass_rigid']['SUVR_vs_std']; k, c = L['slope'], L['intercept']
R = json.load(open('ants/mni_phantom_components_ANTs.json')); N = json.load(open('pet_component_means.json'))
TR = {'flutemetamol': (121.42, -121.16), 'PiB': (100 / 1.067, -100 * 1.009 / 1.067), 'florbetaben': (153.4, -154.9), 'florbetapir': (175.56, -182.64)}
Q = {n: json.load(open(f'model_v3/{n}/QC.json')) for n in R}
loss = {n: 100 * (1 - Q[n]['CTX_fixed_GM_WM_CSF_ml'][0] / Q['F0']['CTX_fixed_GM_WM_CSF_ml'][0]) for n in R}
def s_mni(n, f, cT, cW):
    g = lambda r: cT * R[n][f'{f}|cer|{r}'] + R[n][f'{f}|cbl|{r}'] + cW * R[n][f'{f}|wm|{r}']; return g('CTX') / g('WC')
def s_nat(n, f, cT, cW):
    d = lambda r: N['v3_' + n][f'{f}|1mm|{r}']; g = lambda r: cT * d(r)['cer'] + d(r)['cbl'] + cW * d(r)['wm']; return g('CTX') / g('WC')
def solve(fn, target, f, cW):
    lo, hi = 0, 30
    for _ in range(80):
        x = (lo + hi) / 2
        if fn('F0', f, x, cW) < target: lo = x
        else: hi = x
    return x
rows = []; conds = [n for n in R if n != 'F0']
for tr, (a, b) in TR.items():
    for f in [4, 6, 8]:
        for cW in [1.5, 2.0, 2.5]:
            for cl in [0, 25, 100]:
                t = (cl - b) / a
                for pipe, fn, tgt, scale in [('MNI_ANTs', s_mni, k * t + c, a / k), ('native_fixed', s_nat, t, a)]:
                    cT = solve(fn, tgt, f, cW); s0 = fn('F0', f, cT, cW)
                    for n in conds:
                        rows.append(dict(tracer=tr, FWHM=f, cW=cW, anchor_CL=cl, pipeline=pipe, condition=n, CTX_GM_loss_pct=round(loss[n], 3), cT=round(cT, 4), dCL=round(scale * (fn(n, f, cT, cW) - s0), 3)))
with open('ants/CL_ANTs_vs_native.csv', 'w') as fh:
    w = csv.DictWriter(fh, fieldnames=rows[0]); w.writeheader(); w.writerows(rows)
def sl(tr, f, cW, cl, pipe):
    rr = [r for r in rows if r['tracer'] == tr and r['FWHM'] == f and r['cW'] == cW and r['anchor_CL'] == cl and r['pipeline'] == pipe and not r['condition'].startswith('F4_V')]
    x = [r['CTX_GM_loss_pct'] for r in rr]; y = [r['dCL'] for r in rr]; p = np.polyfit(x, y, 1)
    return round(p[0], 3), round(np.corrcoef(x, y)[0, 1] ** 2, 4), {r['condition']: r['dCL'] for r in rr}
out = {}
for tr in TR:
    for cl in [0, 25, 100]:
        a_ = sl(tr, 6, 2.0, cl, 'MNI_ANTs'); b_ = sl(tr, 6, 2.0, cl, 'native_fixed')
        out[f'{tr}|CL{cl}'] = dict(slope_ANTs=a_[0], R2_ANTs=a_[1], slope_native=b_[0], C20_ANTs=a_[2]['C20'], C20_native=b_[2]['C20'], F4_ANTs=a_[2]['F4'])
        print(f"{tr:12s} CL{cl:3d}  ANTs {a_[0]:.3f} (R2 {a_[1]:.3f})  native {b_[0]:.3f} | C20 ANTs {a_[2]['C20']} native {b_[2]['C20']} | F4 ANTs {a_[2]['F4']} native {b_[2]['F4']}")
for f in [4, 8]:
    print('FMM CL100 FWHM', f, 'ANTs', sl('flutemetamol', f, 2.0, 100, 'MNI_ANTs')[0], 'native', sl('flutemetamol', f, 2.0, 100, 'native_fixed')[0])
for cW in [1.5, 2.5]:
    print('FMM CL25 cW', cW, 'ANTs', sl('flutemetamol', 6, cW, 25, 'MNI_ANTs')[0], 'native', sl('flutemetamol', 6, cW, 25, 'native_fixed')[0])
print('V-series FMM CL100 FWHM6 ANTs:', [r['dCL'] for r in rows if r['tracer'] == 'flutemetamol' and r['FWHM'] == 6 and r['cW'] == 2.0 and r['anchor_CL'] == 100 and r['pipeline'] == 'MNI_ANTs' and r['condition'] in ('F4', 'F4_V25', 'F4_V50')])
print('T1->template NCC', {n: round(R[n]['affine_ncc'], 3) for n in R})
json.dump(out, open('ants/phantom_ANTs_summary.json', 'w'), indent=1)
