"""55b — Control for step 55: are the cell-type scores specific, or would any six averages of CpGs absorb the fibrosis signal?

Repeats the adjusted model of step 55 replacing the six cell-type scores by (a) six scores built from random non-marker CpGs
(same numbers of CpGs, 20 draws), (b) the first six principal components of the non-marker CpGs, and (c) each cell-type score alone.
Reports the median ratio adjusted / unadjusted effect over the CpGs with P < 0.001 without adjustment, and the association of
advanced fibrosis with the scores themselves (R2 of fibrosis on the scores).

Usage: python 55b_methylome_random_score_control.py <samples.csv> <manifest> <bed> <cache_dir> <outdir>
Output: Table_ME6_score_specificity.csv
"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext_meth import load
from scipy import stats
SAMP, MANI, BED, CACHE, OUT = sys.argv[1:6]; rng = np.random.default_rng(20261204)
D = load(SAMP, MANI, BED, CACHE); Mv, PK, ct, mi, adv = D['Mv'], D['PK'], D['ct'], D['mi'], D['adv']
mu = Mv.mean(1, keepdims=True); sdv = Mv.std(1, keepdims=True); types = [c for c in sorted(set(ct) - {''}) if (ct == c).sum() >= 100]; sizes = [int((ct == c).sum()) for c in types]; T = np.where(ct == '')[0]
sc = lambda rows: ((Mv[rows] - mu[rows]) / sdv[rows]).mean(0)
S = np.column_stack([sc(np.where(ct == c)[0]) for c in types])
base = D['base']
sub = rng.choice(T, 60000, replace=False)          # the comparison of ratios uses a random 60,000 non-marker CpGs
Y = Mv[sub].T.astype(float)
def eff(X):
    Bc = np.linalg.pinv(X.T @ X) @ X.T @ Y; r = Y - X @ Bc; df = X.shape[0] - np.linalg.matrix_rank(X); se = np.sqrt((r ** 2).sum(0) / df * np.linalg.pinv(X.T @ X)[-1, -1]); return Bc[-1], 2 * stats.t.sf(np.abs(Bc[-1] / se), df)
def r2(Sx):
    X = np.column_stack([base, Sx]); f = X @ np.linalg.lstsq(X, adv, rcond=None)[0]; f0 = base @ np.linalg.lstsq(base, adv, rcond=None)[0]; return 1 - ((adv - f) ** 2).sum() / ((adv - f0) ** 2).sum()
bU, pU = eff(np.column_stack([base, adv])); g = pU < 1e-3; rows = []
def row(lab, Sx):
    bA, pA = eff(np.column_stack([base, Sx, adv])); return {'scores in the model': lab, 'median ratio adjusted / unadjusted': round(float(np.median(bA[g] / bU[g])), 3), 'CpGs still P < 0.001 (of %d)' % g.sum(): int((pA[g] < 1e-3).sum()), 'fibrosis variance explained by the scores (partial R2)': round(r2(Sx), 3)}
rows.append(row('six cell-type scores', S))
for j, c in enumerate(types): rows.append(row(f'{c} score alone', S[:, [j]]))
rest = np.setdiff1d(T, sub); rr = []
for d in range(20):
    Sx = np.column_stack([sc(rng.choice(rest, n, replace=False)) for n in sizes]); rr.append(row('random', Sx))
rr = pd.DataFrame(rr); rows.append({'scores in the model': 'six scores from random CpGs (median of 20 draws; range)', 'median ratio adjusted / unadjusted': '%.3f (%.3f to %.3f)' % (rr.iloc[:, 1].median(), rr.iloc[:, 1].min(), rr.iloc[:, 1].max()), rr.columns[2]: int(rr.iloc[:, 2].median()), rr.columns[3]: round(rr.iloc[:, 3].median(), 3)})
Z = ((Mv[rng.choice(rest, 50000, replace=False)]).T); Z = Z - Z.mean(0); U, s, _ = np.linalg.svd(Z, full_matrices=False); rows.append(row('first principal component of other CpGs', U[:, :1])); rows.append(row('first six principal components of other CpGs', U[:, :6]))
ME6 = pd.DataFrame(rows); ME6.to_csv(f'{OUT}/Table_ME6_score_specificity.csv', index=False); pd.set_option('display.width', 250, 'display.max_colwidth', 70); print(ME6.to_string(index=False)); print('DONE')
