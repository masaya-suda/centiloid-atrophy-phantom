"""Inter-rater agreement of the visual MTA scores (three raters, blinded, 7 conditions x 2 sides).
ICC(2,1) absolute agreement and ICC(3,1) consistency (Shrout & Fleiss), mean pairwise quadratic-weighted
kappa (Light), Kendall's W; 95% CIs by bootstrap over conditions (both sides of a condition resampled together).
Usage: python mta_agreement.py [mta_scores.csv]
"""
import sys, itertools
import numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else 'mta_scores.csv')
R = ['rater_TS', 'rater_HM', 'rater_KS']
def icc(X):
    n, k = X.shape; gm = X.mean()
    msr = k * ((X.mean(1) - gm) ** 2).sum() / (n - 1); msc = n * ((X.mean(0) - gm) ** 2).sum() / (k - 1)
    mse = ((X - X.mean(1, keepdims=True) - X.mean(0, keepdims=True) + gm) ** 2).sum() / ((n - 1) * (k - 1))
    return (msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n), (msr - mse) / (msr + (k - 1) * mse)
def wkappa(a, b, K=5):
    O = np.zeros((K, K))
    for i, j in zip(a, b): O[i, j] += 1
    O /= O.sum(); E = np.outer(O.sum(1), O.sum(0)); W = (np.subtract.outer(np.arange(K), np.arange(K))) ** 2
    return 1 - (W * O).sum() / (W * E).sum()
def kendall_w(X):
    from scipy.stats import rankdata
    Rk = np.column_stack([rankdata(X[:, j]) for j in range(X.shape[1])]); n, m = Rk.shape
    S = ((Rk.sum(1) - m * (n + 1) / 2) ** 2).sum()
    T = sum(((np.unique(X[:, j], return_counts=True)[1]) ** 3 - np.unique(X[:, j], return_counts=True)[1]).sum() for j in range(m))
    return 12 * S / (m ** 2 * (n ** 3 - n) - m * T)
def stats(df):
    X = df[R].to_numpy(float); a, c = icc(X)
    kap = {f'{p}-{q}': wkappa(df[p], df[q]) for p, q in itertools.combinations(R, 2)}
    return dict(ICC2_1=a, ICC3_1=c, mean_wkappa=np.mean(list(kap.values())), kendall_W=kendall_w(X), **kap)
est = stats(d)
rng = np.random.default_rng(20261229); conds = d.condition.unique(); B = []
for _ in range(5000):
    s = pd.concat([d[d.condition == c] for c in rng.choice(conds, len(conds))])
    if s[R].to_numpy().std() == 0: continue
    with np.errstate(all='ignore'): B.append(stats(s))
B = pd.DataFrame(B)
out = pd.DataFrame({'estimate': est, 'ci_lo': B.quantile(0.025), 'ci_hi': B.quantile(0.975)}).round(3)
print(out.to_string())
print('\nscores by condition (right/left):')
for c in conds:
    s = d[d.condition == c]; print(f'{c:7s}', '  '.join(f'{r[6:]} {s[r].iloc[0]}/{s[r].iloc[1]}' for r in R))
out.to_csv('mta_agreement.csv')
