"""Regional amyloid-specific uptake pattern from a clinical [18F]flutemetamol cohort (R2-4).

Clinical images are NOT distributed (ethics approval M-2025-428, Nippon Medical School).
Input : a folder of 90-min SUVR images already spatially normalized to MNI space, one NIfTI per scan
        (any file names; nothing else about the patient is read), the standard Centiloid VOIs
        voi_ctx_2mm.nii / voi_WhlCbl_2mm.nii (GAAIN), and the SPM Neuromorphometrics labels
        (labels_Neuromorphometrics.nii / .xml).
Output: group-level table only (regional_amyloid_pattern_90min.csv); no per-scan values are written.

Each image is divided by its whole-cerebellum mean. CL = 121.42 * SUVR_CTX - 121.16.
Amyloid-specific uptake of a region = mean(positive, CL >= 30) - mean(negative, CL < 10),
expressed relative to the CTX difference and to the precuneus/posterior cingulate.
Usage: python regional_uptake_90min.py <image_dir> <voi_dir> <spm_tpm_dir>
"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'online_resource_1' / '1_phantom_model' / 'scripts'))
from nii import load  # noqa: E402

img_dir, voi_dir, tpm_dir = map(Path, sys.argv[1:4])
ctx, Ac, _ = load(voi_dir / 'voi_ctx_2mm.nii')
wc = load(voi_dir / 'voi_WhlCbl_2mm.nii')[0]
lab, Al, _ = load(tpm_dir / 'labels_Neuromorphometrics.nii')
# labels resampled to the 2-mm VOI grid (nearest neighbour)
I, J, K = np.meshgrid(*[np.arange(s) for s in ctx.shape], indexing='ij')
W = Ac @ np.vstack([I.ravel(), J.ravel(), K.ravel(), np.ones(I.size)])
V = np.rint(np.linalg.inv(Al) @ W).astype(int)[:3]
ok = np.all((V >= 0) & (V < np.array(lab.shape)[:, None]), axis=0)
lab2 = np.zeros(I.size, np.int32)
lab2[ok] = lab[V[0, ok], V[1, ok], V[2, ok]]
lab2 = lab2.reshape(ctx.shape)
xml = (tpm_dir / 'labels_Neuromorphometrics.xml').read_text(encoding='utf8', errors='ignore')
names = {int(i): n for i, n in re.findall(r'<index>(\d+)</index>\s*<name>([^<]+)</name>', xml)}
GROUPS = {'precuneus_PCC': ['PCu ', 'PCgG '],
          'frontal': ['ACgG', 'AOrG', 'FRP', 'GRe', 'LOrG', 'MFC', 'MFG', 'MOrG', 'MSFG', 'OpIFG', 'OrIFG', 'POrG',
                      'SCA', 'SFG', 'TrIFG', 'FO '],
          'lateral_temporal': ['ITG', 'MTG', 'STG', 'TMP', 'PP ', 'PT ', 'TTG'],
          'parietal': ['AnG', 'SMG', 'SPL', 'PO '],
          'occipital': ['Calc', 'Cun', 'IOG', 'LiG', 'MOG', 'OCP', 'OFuG', 'SOG'],
          'sensorimotor': ['PrG', 'PoG', 'MPrG', 'MPoG', 'SMC', 'CO '],
          'medial_temporal': ['Ent', 'PHG', 'Hippocampus', 'Amygdala'],
          'fusiform': ['FuG'], 'insula': ['AIns', 'PIns'], 'middle_cingulate': ['MCgG']}
masks = {g: np.isin(lab2, [i for i, n in names.items() if any(k in n + ' ' for k in keys)])
         for g, keys in GROUPS.items()}

rows = []
for f in sorted(p for p in img_dir.iterdir() if p.suffix in ('.nii', '.gz')):
    a = load(f)[0]
    a = a / np.nanmean(a[wc > 0.5])                     # whole-cerebellum reference
    rows.append({'CTX': np.nanmean(a[ctx > 0.5]), **{g: np.nanmean(a[m]) for g, m in masks.items()}})
R = pd.DataFrame(rows)
R['CL'] = 121.42 * R.CTX - 121.16
pos, neg = R.CL >= 30, R.CL < 10
print('scans', len(R), ' positive', int(pos.sum()), ' negative', int(neg.sum()))
exc = R.loc[pos, 'CTX'].mean() - R.loc[neg, 'CTX'].mean()
rng = np.random.default_rng(1)
out = []
for g in GROUPS:
    e = R.loc[pos, g].mean() - R.loc[neg, g].mean()
    P, N = R[pos], R[neg]
    bs = [(P[g].sample(len(P), replace=True, random_state=rng.integers(1e9)).mean()
           - N[g].sample(len(N), replace=True, random_state=rng.integers(1e9)).mean()) / exc for _ in range(2000)]
    out.append(dict(region=g, specific_rel_CTX=e / exc, ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5)))
T = pd.DataFrame(out)
T['weight_vs_PCu_PCC'] = T.specific_rel_CTX / T.specific_rel_CTX.iloc[0]
print(T.round(2).to_string(index=False))
T.round(4).to_csv('regional_amyloid_pattern_90min.csv', index=False)
