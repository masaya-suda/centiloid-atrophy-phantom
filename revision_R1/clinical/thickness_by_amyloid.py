"""Regional cortical thinning in amyloid-positive vs amyloid-negative patients (R2-4),
used to set the posterior-predominant atrophy weights.

Clinical data are NOT distributed. Input: one CSV with one row per patient and the columns
  amyloid ('p' or 'n'), age (years), sex ('F' or 'M'), and Desikan-Killiany cortical thickness
  for each hemisphere as l<region> / r<region> (CAT12 surface-based morphometry; e.g. lprecuneus).
Output: group-level table only (thickness_pos_vs_neg.csv): age- and sex-adjusted difference (%)
  of positive vs negative for each cortical group.
Usage: python thickness_by_amyloid.py <table.csv>
"""
import sys
import numpy as np
import pandas as pd

m = pd.read_csv(sys.argv[1])
m = m[m.amyloid.isin(['p', 'n'])].copy()
m['pos'] = (m.amyloid == 'p').astype(float)
m['fem'] = (m.sex == 'F').astype(float)
G = {'entorhinal_parahipp': ['entorhinal', 'parahippocampal'],
     'temporal_assoc': ['superiortemporal', 'middletemporal', 'inferiortemporal', 'bankssts', 'fusiform', 'temporalpole',
                        'transversetemporal'],
     'posterior_assoc': ['inferiorparietal', 'superiorparietal', 'supramarginal', 'precuneus', 'posteriorcingulate',
                         'isthmuscingulate'],
     'frontal_assoc': ['superiorfrontal', 'rostralmiddlefrontal', 'caudalmiddlefrontal', 'parsopercularis',
                       'parstriangularis', 'parsorbitalis', 'lateralorbitofrontal', 'medialorbitofrontal', 'frontalpole',
                       'rostralanteriorcingulate', 'caudalanteriorcingulate'],
     'occipital': ['lateraloccipital', 'cuneus', 'lingual', 'pericalcarine'],
     'sensorimotor': ['precentral', 'postcentral', 'paracentral'], 'insula': ['insula']}
for g, rs in G.items():
    m[g] = m[[s + r for r in rs for s in 'lr']].mean(axis=1)
m = m.dropna(subset=list(G) + ['age'])
print('n', len(m), m.amyloid.value_counts().to_dict())
X = np.column_stack([np.ones(len(m)), m.pos, m.age, m.fem])
rows = []
for g in G:
    y = m[g].values
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    neg_adj = b[0] + b[2] * m.age.mean() + b[3] * m.fem.mean()
    e = y - X @ b
    se = np.sqrt((e ** 2).sum() / (len(y) - 4) * np.linalg.inv(X.T @ X)[1, 1])
    rows.append(dict(group=g, neg_mean=m[m.pos == 0][g].mean(), pos_mean=m[m.pos == 1][g].mean(),
                     raw_diff_pct=100 * (m[m.pos == 1][g].mean() / m[m.pos == 0][g].mean() - 1),
                     adj_diff_pct=100 * b[1] / neg_adj, se_pct=100 * se / neg_adj))
R = pd.DataFrame(rows)
print(R.round(2).to_string(index=False))
R.to_csv('thickness_pos_vs_neg.csv', index=False)
