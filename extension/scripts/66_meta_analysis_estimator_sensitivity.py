"""66 — Does the result depend on the meta-analysis estimator?

The primary analysis pools cohorts with the DerSimonian-Laird estimate of the between-cohort variance and a normal test (ext_common.dl_meta,
dl_scalar). With five to eight cohorts that test can be too liberal. Here the same per-cohort estimates are pooled with the restricted
maximum likelihood (REML) estimate of the between-cohort variance and the Hartung-Knapp standard error, tested against a t distribution with
k - 1 degrees of freedom. Two versions are given: Hartung-Knapp as published, and the truncated version in which the variance is never
smaller than that of the usual random-effects estimate (the more conservative of the two).

    ME1. Robust genes of the four models (stage and NAS, without and with cell-type scores) under each estimator; the rule is unchanged
         (FDR < 0.05, at least five cohorts, same sign in all but at most one, nominal in that direction in at least three).
         How many of the original robust genes remain, and with what sign.
    ME2. Change of slope at F2 of the 15 scores of step 57 (per-cohort hinge estimates of Table_ST3), pooled under each estimator, with the
         95 % interval, P and Benjamini-Hochberg q over the 15 scores.

Usage: python 66_meta_analysis_estimator_sensitivity.py <primary_per_cohort.pkl> <Table_ST3_per_cohort.csv> <outdir>
Output: Table_ME1_robust_genes_by_estimator.csv, Table_ME2_hinge_by_estimator.csv, Table_ME3_per_gene_REML_HK.csv.gz
"""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
PERF, ST3F, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True)


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]; return np.minimum(q, 1)


def pool(b, se, iters=200):
    """Rows are features, columns cohorts (NaN where absent). Returns DL and REML estimates with normal, Hartung-Knapp and truncated Hartung-Knapp tests."""
    b = np.asarray(b, float); se = np.asarray(se, float); ok = np.isfinite(b) & np.isfinite(se); k = ok.sum(1); v = np.where(ok, se ** 2, 1.0); y = np.where(ok, b, 0.0)
    w = ok / v; mu = (w * y).sum(1) / w.sum(1); Q = (w * (y - mu[:, None]) ** 2).sum(1); t_dl = np.clip((Q - (k - 1)) / (w.sum(1) - (w ** 2).sum(1) / w.sum(1)), 0, None)
    def fit(t):
        ws = ok / (v + t[:, None]); m = (ws * y).sum(1) / ws.sum(1); return ws, m
    t = t_dl.copy()
    for _ in range(iters):  # REML, Fisher scoring in its fixed-point form
        ws, m = fit(t); t = np.clip((ws ** 2 * ((y - m[:, None]) ** 2 - v)).sum(1) / (ws ** 2).sum(1) + 1 / ws.sum(1), 0, None)
    out = {}
    for lab, tt in [('DL', t_dl), ('REML', t)]:
        ws, m = fit(tt); s = np.sqrt(1 / ws.sum(1)); out[lab] = (m, s, 2 * stats.norm.sf(np.abs(m / s)), s * 1.96)
        if lab == 'REML':
            qhk = (ws * (y - m[:, None]) ** 2).sum(1) / (k - 1); tc = stats.t.ppf(0.975, k - 1)
            for l2, qq in [('REML, Hartung-Knapp', qhk), ('REML, Hartung-Knapp truncated', np.maximum(qhk, 1))]:
                s2 = s * np.sqrt(qq); out[l2] = (m, s2, 2 * stats.t.sf(np.abs(m / s2), k - 1), s2 * tc)
    return out, k


PER = pickle.load(open(PERF, 'rb')); CO = list(PER); rows = []; keep = {}
for key, nm in [('U_fib', 'stage, not adjusted'), ('A_fib', 'stage, adjusted'), ('U_nas', 'NAS, not adjusted'), ('A_nas', 'NAS, adjusted (activity)')]:
    b = pd.DataFrame({a: PER[a][key + '_lfc'] for a in CO}); se = pd.DataFrame({a: PER[a][key + '_se'] for a in CO}); b = b[b.notna().sum(1) >= 5]; se = se.loc[b.index]
    res, k = pool(b.values, se.values); zc = (b / se).values; base = None
    for lab, (m, s, p, hw) in res.items():
        sg = np.sign(m)[:, None]; same = ((np.sign(zc) == sg) & np.isfinite(zc)).sum(1); nom = ((np.abs(zc) > 1.96) & (np.sign(zc) == sg)).sum(1); q = bh(p); rob = (q < 0.05) & (same >= k - 1) & (nom >= 3)
        if lab == 'DL': base = rob; base_sign = np.sign(m)
        rows.append({'model': nm, 'estimator': lab, 'genes tested': len(b), 'FDR < 0.05': int((q < 0.05).sum()), 'robust genes': int(rob.sum()), 'of the robust genes of the primary analysis, still robust': int((rob & base).sum()),
                     'the same, %': round(100 * (rob & base).mean() / max(base.mean(), 1e-12), 1), 'of them with the same sign, %': round(100 * (np.sign(m)[rob & base] == base_sign[rob & base]).mean(), 1) if (rob & base).any() else np.nan,
                     'of the robust genes of the primary analysis, nominal (P < 0.05)': int(((p < 0.05) & base).sum())})
        keep[(key, lab)] = pd.DataFrame({'estimate': m, 'se': s, 'P': p, 'q': q, 'robust': rob}, index=b.index)
ME1 = pd.DataFrame(rows); ME1.to_csv(f'{OUT}/Table_ME1_robust_genes_by_estimator.csv', index=False); print(ME1.to_string())
pd.concat({'%s | %s' % k_: d for k_, d in keep.items() if k_[1] == 'REML, Hartung-Knapp'}, axis=1).to_csv(f'{OUT}/Table_ME3_per_gene_REML_HK.csv.gz')

ST3 = pd.read_csv(ST3F); h = ST3[ST3.quantity == 'change of slope at F2 (late minus early)']; B = h.pivot(index='score', columns='cohort', values='estimate'); S = h.pivot(index='score', columns='cohort', values='se'); res, k = pool(B.values, S.values); rows = []
for lab, (m, s, p, hw) in res.items():
    q = bh(p)
    for i, sc in enumerate(B.index): rows.append({'score': sc, 'estimator': lab, 'cohorts': int(k[i]), 'change of slope at F2': round(m[i], 3), '95% interval': '%.2f to %.2f' % (m[i] - hw[i], m[i] + hw[i]), 'P': float('%.3g' % p[i]), 'q (Benjamini-Hochberg over the scores)': float('%.3g' % q[i])})
ME2 = pd.DataFrame(rows); ME2.to_csv(f'{OUT}/Table_ME2_hinge_by_estimator.csv', index=False); print(ME2.pivot(index='score', columns='estimator', values=['change of slope at F2', '95% interval', 'P', 'q (Benjamini-Hochberg over the scores)']).to_string()); print('DONE')
