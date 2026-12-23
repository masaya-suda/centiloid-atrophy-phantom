import sys, itertools, numpy as np, json
sys.path.insert(0, '<WORK>/v3')
from nii import load
S = '<INPUT>/Analysis/multi_anatomy/spm_stability'
O = '<INPUT>/Analysis/multi_anatomy/spm'
R = '<INPUT>/clode/phantom_spm/work'
T = load('<INPUT>/spm/canonical/avg152T1.nii')[0]; brain = T > np.percentile(T, 60)
conds = ['F0', 'F2', 'F4', 'C20']
def img(p): return np.nan_to_num(load(p)[0])
def pairstat(I):
    rs = [np.corrcoef(I[a][brain], I[b][brain])[0, 1] for a, b in itertools.combinations(conds, 2)]
    return round(float(np.min(rs)), 3), round(float(np.median(rs)), 3)
out = {}
for an in ['ref', 's04', 's18']:
    orig = {c: img(f'{R}/{c}/wmr.nii') if an == 'ref' else img(f'{O}/{an}/work/{c}/wmr.nii') for c in conds}
    out[f'{an}|original'] = pairstat(orig)
    for v in ['strip', 'noise']:
        out[f'{an}|{v}'] = pairstat({c: img(f'{S}/{v}/{an}_{c}/wmr.nii') for c in conds})
for c in ['F0', 'F2']:
    a = img(f'{O}/s04/work/{c}/wmr.nii'); b = img(f'{S}/orig_repeat/s04_{c}/wmr.nii')
    out[f's04|repeat_{c}_r'] = round(float(np.corrcoef(a[brain], b[brain])[0, 1]), 4); out[f's04|repeat_{c}_maxabs'] = float(np.abs(a - b).max())
for k, v in out.items(): print(k, v)
json.dump(out, open('<WORK>/spmqc_multi/stability_test.json', 'w'), indent=1)
