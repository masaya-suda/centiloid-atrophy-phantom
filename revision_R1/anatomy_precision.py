"""R1-2: precision of the five-anatomy mean slope (mean, SD, t-based 95% CI with df = 4,
leave-one-out shift, and the CI half-width projected for n = 20).

Inputs : online_resource_2/1_multi_anatomy/slopes_all.json (native fixed VOIs)
         online_resource_2/2_spm25_standard_space/spm25_noisyT1_slopes_all.json
Output : revision_R1/results/anatomy_precision.csv
"""
import json
import numpy as np
import pandas as pd
from scipy import stats
from _paths import MULTI, SPM, OUT

nat = json.load(open(MULTI / 'slopes_all.json'))
spm = json.load(open(SPM / 'spm25_noisyT1_slopes_all.json'))
NAT_KEYS = ['../v3', 's04', 's05', 's06', 's18']        # '../v3' = baseline anatomy
SPM_KEYS = ['ref', 's04', 's05', 's06', 's18']
LABELS = ['Baseline', 'S04', 'S05', 'S06', 'S18']


def summarise(values):
    v = np.asarray(values, float); n = len(v); m = v.mean(); sd = v.std(ddof=1)
    hw = stats.t.ppf(0.975, n - 1) * sd / np.sqrt(n)
    loo = np.array([np.delete(v, i).mean() for i in range(n)])
    return dict(mean=m, sd=sd, ci_lo=m - hw, ci_hi=m + hw, ci_hw=hw, cv_pct=100 * sd / abs(m),
                vmin=v.min(), vmax=v.max(), loo_max_shift=np.abs(loo - m).max(),
                hw_n20=stats.t.ppf(0.975, 19) * sd / np.sqrt(20))


rows = []
for space, data, keys in [('native', nat, NAT_KEYS), ('SPM25', spm, SPM_KEYS)]:
    for tracer in ['flutemetamol', 'PiB', 'florbetaben', 'florbetapir']:
        for cl in (0, 25, 100):
            k = f'{tracer}|6|2.0|{cl}'                     # FWHM 6 mm, c_W = 2.0
            v = [data[a][k]['slope'] for a in keys]
            rows.append(dict(space=space, tracer=tracer, CL=cl, **dict(zip(LABELS, v)), **summarise(v)))
T = pd.DataFrame(rows)

print('c_W range, baseline anatomy, flutemetamol, FWHM 6 mm:')
for cl in (0, 25, 100):
    cw = [nat['../v3'][f'flutemetamol|6|{c}|{cl}']['slope'] for c in ('1.5', '2.0', '2.5')]
    print(f'  {cl:>3} CL', np.round(cw, 3), ' range', round(max(cw) - min(cw), 3))
pd.set_option('display.width', 250)
print(T[T.tracer == 'flutemetamol'].round(3).to_string(index=False))
OUT.mkdir(exist_ok=True)
T.round(4).to_csv(OUT / 'anatomy_precision.csv', index=False)
