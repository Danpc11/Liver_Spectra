"""48 — Checks asked for by the second external review, on the primary model (step 44).

(1) Held-out validation of the module scores with the modules also built without the held-out cohort.
    For every cohort left out: activity genes = robust in the other seven; modules = Ward clustering (four clusters) of those genes
    on their mean within-cohort correlation in the training cohorts only, named by the rule of step 31 (clusters with more than
    half of their genes up: larger = M2, smaller = M3; the others: smaller = M1, larger = M4). A fold is used only if the rule
    finds two clusters of each kind. Scores in the held-out cohort: I = M3, H = M2 - M1, A = all genes, C = composition genes.
    Step 35 selected the genes without the held-out cohort but took the modules from all eight cohorts.
(2) Permutation null of the activity axis under the design of the primary model: linear model with the long-gene index, marker
    and IEG genes fitted but not tested, and permutation of the residuals of the model without NAS (Freedman-Lane), which keeps
    the relation of NAS with stage and the other covariates. Step 35 permuted NAS itself in the model of step 21.
    This null is for the linear version of the model; the pyDESeq2 fits of step 44 are not permuted.
(3) Attenuation of the fibrosis effect by the composition scores, per gene: ratio of the composition-adjusted to the unadjusted
    meta-analytic log2 fold change per stage, for the genes robust without adjustment, with a bootstrap interval over genes and
    the range across leave-one-cohort-out estimates; and the bookkeeping of the two robust lists.

Usage: python 48_review_checks_primary_model.py <repo_root> <geo_dir> <geo_series.pkl> <primary_per_cohort.pkl> <outdir> [n_permutations=30]
Output: Table_RV1_held_out_modules_per_fold.csv, Table_RV2_held_out_modules_pooled.csv, Table_RV3_permutation_null_primary_design.csv, Table_RV4_attenuation.csv
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import linkage, fcluster
import statsmodels.formula.api as smf
import pyannotables as pa
from ext_common import COHORTS, NAMES, MARKERS, IEG, dl_meta, dl_scalar, design_covariates, set_score, zc

PER = pickle.load(open(sys.argv[4], 'rb')); OUT = sys.argv[5]; NPERM = int(sys.argv[6]) if len(sys.argv) > 6 else 30; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(20261204)
T = pa.tables()['homo_sapiens-GRCh38-ensembl100']; T = T[~T.index.duplicated()]; GLEN = (T['End'] - T['Start']).astype(float)
names_all = NAMES.astype(str); NOT_TESTED = set(names_all.index[np.any([names_all.str.match(p).values for p in MARKERS.values()], axis=0) | names_all.isin(IEG).values])
CACHE = {}
for acc in COHORTS:
    L, Z, md, cov = design_covariates(acc); g = GLEN.reindex(Z.index).dropna(); g = g[~g.index.isin(NOT_TESTED)]; lgi = Z.loc[g.index[g >= g.quantile(.9)]].mean() - Z.loc[g.index[g <= g.quantile(.1)]].mean(); md['lgi'] = ((lgi - lgi.mean()) / lgi.std()).values; CACHE[acc] = (L, Z, md, cov)

# ---------- (1) modules built without the held-out cohort ----------
rows = []
for test in COHORTS:
    tr = [c for c in COHORTS if c != test]; a = dl_meta(PER, 'A_nas', tr); f = dl_meta(PER, 'U_fib', tr); up = set(a.index[a.robust & (a.z > 0)]); dn = set(a.index[a.robust & (a.z < 0)]); genes = sorted(up | dn)
    common = [g for g in genes if all(g in CACHE[c][0].index for c in tr)]; R = sum(np.corrcoef(CACHE[c][0].loc[common].values) for c in tr) / len(tr); cl = pd.Series(fcluster(linkage(R, method='ward'), 4, 'maxclust'), index=common)
    fu = cl.groupby(cl).apply(lambda s: np.mean([g in up for g in s.index])); size = cl.value_counts(); downs = sorted([c for c in size.index if fu[c] < .5], key=lambda c: size[c]); ups = sorted([c for c in size.index if fu[c] >= .5], key=lambda c: -size[c])
    L, Z, md, cov = CACHE[test]; d = pd.DataFrame({'A': zc(set_score(Z, up, dn)), 'C': zc(set_score(Z, f.index[f.robust & (f.z > 0)], f.index[f.robust & (f.z < 0)])), 'nas': md.nas.values, 'stage': md.fib.values - 1}, index=Z.columns); ok = len(ups) >= 2 and len(downs) >= 2
    r_ = {'held-out cohort': test, 'activity genes in the other seven': len(genes), 'clustered': len(common), 'clusters mostly up / mostly down': f'{len(ups)} / {len(downs)}', 'four modules by the rule of step 31': ok}
    if ok:
        M1, M4, M2, M3 = [set(cl.index[cl == c]) for c in (downs[0], downs[1], ups[0], ups[1])]; d['I'] = zc(set_score(Z, M3 & up)); d['H'] = zc(set_score(Z, M2 & up, M1 & dn)); r_['sizes M1, M2, M3, M4'] = f'{len(M1)}, {len(M2)}, {len(M3)}, {len(M4)}'
    d = d[d.stage >= 0]
    for k in [k for k in ['H', 'I', 'A', 'C'] if k in d]:
        m_ = smf.ols(f'{k} ~ nas + stage', d).fit(); r_[f'{k} ~ NAS'] = m_.params['nas']; r_[f'{k} ~ NAS se'] = m_.bse['nas']; r_[f'{k} ~ stage'] = m_.params['stage']; r_[f'{k} ~ stage se'] = m_.bse['stage']
    rows.append(r_); print(test, r_['clusters mostly up / mostly down'], r_.get('sizes M1, M2, M3, M4', 'no four modules'), flush=True)
RV1 = pd.DataFrame(rows); RV1.round(4).to_csv(f'{OUT}/Table_RV1_held_out_modules_per_fold.csv', index=False); out = []
for k in ['H ~ NAS', 'I ~ NAS', 'A ~ NAS', 'C ~ stage', 'H ~ stage', 'I ~ stage']:
    d = RV1.dropna(subset=[k]); B, s, P = dl_scalar(d[k].values, d[k + ' se'].values); out.append({'claim': k, 'folds with the score defined': len(d), 'pooled beta (SD of the score per unit)': round(B, 3), '95% CI': '%.3f to %.3f' % (B - 1.96 * s, B + 1.96 * s), 'P': float('%.3g' % P), 'folds with the pooled sign': '%d/%d' % ((np.sign(d[k]) == np.sign(B)).sum(), len(d))})
RV2 = pd.DataFrame(out); RV2.to_csv(f'{OUT}/Table_RV2_held_out_modules_pooled.csv', index=False); pd.set_option('display.width', 250, 'display.max_colwidth', 70); print(RV2.to_string(index=False), flush=True)

# ---------- (2) permutation null under the design of the primary model ----------
DES = {}
for acc in COHORTS:
    L, Z, md, cov = CACHE[acc]; Lt = L[~L.index.isin(NOT_TESTED)]; D0 = pd.get_dummies(md[cov + list(MARKERS) + ['ieg', 'lgi', 'fib']], drop_first=True).astype(float); D0.insert(0, 'const', 1.0); X0 = D0.values; x = md.nas.values.astype(float)
    H0 = X0 @ np.linalg.pinv(X0.T @ X0) @ X0.T; Y = Lt.values.T; F0 = H0 @ Y; R0 = Y - F0; xr = x - H0 @ x; df = len(x) - np.linalg.matrix_rank(X0) - 1; DES[acc] = (Lt.index, F0, R0, xr, H0, df)


def fit(perm):
    P_ = {}
    for acc in COHORTS:
        idx, F0, R0, xr, H0, df = DES[acc]; Y = F0 + (R0[rng.permutation(len(xr))] if perm else R0); Yr = Y - H0 @ Y; b = xr @ Yr / (xr @ xr); res = Yr - np.outer(xr, b); se = np.sqrt((res ** 2).sum(0) / df / (xr @ xr)); P_[acc] = pd.DataFrame({'N_nas_lfc': b, 'N_nas_se': se}, index=idx)
    r = dl_meta(P_, 'N_nas', COHORTS); return int(r.robust.sum()), int((r.q < 0.05).sum())


RV3 = pd.DataFrame([('observed', *fit(False))] + [('permutation %d' % (i + 1), *fit(True)) for i in range(NPERM)], columns=['labels', 'robust genes', 'genes with FDR < 0.05']); RV3.to_csv(f'{OUT}/Table_RV3_permutation_null_primary_design.csv', index=False)
p_ = RV3['robust genes'][1:]; print('activity axis, linear model with the design of the primary model: observed robust %d (FDR < 0.05: %d) | %d permutations of residuals: median %g, maximum %d' % (RV3.iloc[0, 1], RV3.iloc[0, 2], NPERM, p_.median(), p_.max()), flush=True)

# ---------- (3) attenuation ----------
U, A = dl_meta(PER, 'U_fib', COHORTS), dl_meta(PER, 'A_fib', COHORTS); Un, An = dl_meta(PER, 'U_nas', COHORTS), dl_meta(PER, 'A_nas', COHORTS); rows = []


def atten(lab, u, a):
    g = u.index[u.robust].intersection(a.index); ratio = (a.lfc[g] / u.lfc[g]); bt = [np.median(ratio.sample(len(ratio), replace=True, random_state=int(s))) for s in rng.integers(0, 1e9, 2000)]; loo = []
    for c in COHORTS:
        tr = [x for x in COHORTS if x != c]; key = 'fib' if 'fibrosis' in lab else 'nas'; uu, aa = dl_meta(PER, 'U_' + key, tr), dl_meta(PER, 'A_' + key, tr); k = g.intersection(uu.index).intersection(aa.index); loo.append(np.median(aa.lfc[k] / uu.lfc[k]))
    rows.append({'genes robust without adjustment': lab, 'n': len(g), 'median ratio adjusted / unadjusted effect': round(ratio.median(), 3), 'bootstrap 95% interval over genes': '%.3f to %.3f' % tuple(np.percentile(bt, [2.5, 97.5])), 'range leaving one cohort out': '%.3f to %.3f' % (min(loo), max(loo)),
                 'median attenuation (%)': round(100 * (1 - ratio.median())), 'genes with more than half of the effect left (%)': round(100 * (ratio > 0.5).mean(), 1), 'genes whose effect changes sign (%)': round(100 * (ratio < 0).mean(), 1),
                 'still FDR < 0.05 after adjustment': int((a.q[g] < 0.05).sum()), 'still robust after adjustment': int(a.robust[g].sum()), 'robust only after adjustment': int((a.robust & ~u.robust.reindex(a.index).fillna(False)).sum())})
atten('fibrosis stage', U, A); atten('NAS', Un, An); RV4 = pd.DataFrame(rows); RV4.to_csv(f'{OUT}/Table_RV4_attenuation.csv', index=False); print(RV4.T.to_string()); print('DONE')
