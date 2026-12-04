"""40 — How much the "robust" label of the meta-analysis depends on the way uncertainty is estimated.

The label of ext_common.dl_meta is: FDR < 0.05 on the DerSimonian-Laird z, same sign in at least k - 1 cohorts, nominal in at least 3.
With eight cohorts the normal approximation of DerSimonian-Laird is anti-conservative. This step reports, for every axis:
    - genes that keep the label in each of the eight leave-one-cohort-out rounds, and genes that keep the sign in all of them;
    - the Hartung-Knapp test and its modified version (variance inflation factor not below 1) with k - 1 degrees of freedom,
      keeping the DerSimonian-Laird heterogeneity and the sign filters; the smallest attainable FDR is given, because with k = 8
      and about 13,600 genes a t test with 7 degrees of freedom may be unable to reach FDR < 0.05 for any gene;
    - the agreement of the per-sample activity score built with the leave-one-out-stable core against the full gene set.

Usage: python 40_robust_label_sensitivity.py <repo_root> <geo_dir> <geo_series.pkl> <two_axes_per_cohort.pkl> <outdir>
Output: Table_R4_robust_label_sensitivity.csv, Table_R5_per_gene_stability.csv.gz, Table_R6_core_vs_full_scores.csv
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
import ext_common as ec

PER = pickle.load(open(sys.argv[4], 'rb')); OUT = sys.argv[5]; os.makedirs(OUT, exist_ok=True); C8 = ec.COHORTS


def meta(key, cohorts):
    b = pd.DataFrame({a: PER[a][key + '_lfc'] for a in cohorts}); se = pd.DataFrame({a: PER[a][key + '_se'] for a in cohorts}); k = b.notna().sum(1); ok = k >= 5; b, se, k = b[ok], se[ok], k[ok]
    w = 1 / se ** 2; mu = (w * b).sum(1) / w.sum(1); Q = (w * b.sub(mu, axis=0) ** 2).sum(1); tau = ((Q - (k - 1)) / (w.sum(1) - (w ** 2).sum(1) / w.sum(1))).clip(lower=0)
    ws = 1 / (se ** 2).add(tau, axis=0); mu = (ws * b).sum(1) / ws.sum(1); v = 1 / ws.sum(1); z = mu / np.sqrt(v); qhk = (ws * b.sub(mu, axis=0) ** 2).sum(1) / (k - 1)
    zc = b / se; same = (np.sign(zc).eq(np.sign(mu), axis=0) & zc.notna()).sum(1); nom = ((zc.abs() > 1.96) & np.sign(zc).eq(np.sign(mu), axis=0)).sum(1)
    o = pd.DataFrame({'mu': mu, 'z': z, 'k': k, 'p_dl': 2 * stats.norm.sf(z.abs()), 'p_hk': 2 * stats.t.sf((mu / np.sqrt(qhk * v)).abs(), k - 1), 'p_mhk': 2 * stats.t.sf((mu / np.sqrt(np.maximum(qhk, 1) * v)).abs(), k - 1), 'I2': ((Q - (k - 1)) / Q).clip(lower=0)})
    for c in ['dl', 'hk', 'mhk']: o['q_' + c] = ec.bh(o['p_' + c].values)
    o['filters'] = (same >= k - 1) & (nom >= 3); o['robust'] = o.filters & (o.q_dl < 0.05); return o


AX = {'A_nas': 'activity (composition-adjusted NAS)', 'A_fib': 'fibrosis, composition-adjusted', 'U_fib': 'fibrosis, unadjusted (composition)', 'U_nas': 'NAS, unadjusted'}; rows, G = [], []
for key, lab in AX.items():
    m = meta(key, C8); lo = {c: meta(key, [x for x in C8 if x != c]) for c in C8}
    rounds = sum(lo[c].robust.reindex(m.index).fillna(False).astype(int) for c in C8); sign = sum((np.sign(lo[c].mu.reindex(m.index)) == np.sign(m.mu)).astype(int) for c in C8)
    rows.append({'axis': lab, 'robust label': int(m.robust.sum()), 'keep the label in all 8 leave-one-cohort-out rounds': int((m.robust & (rounds == 8)).sum()), 'in at least 6 rounds': int((m.robust & (rounds >= 6)).sum()),
                 'same sign in all 8 rounds': int((m.robust & (sign == 8)).sum()), 'Hartung-Knapp, FDR < 0.05 + filters': int((m.filters & (m.q_hk < 0.05)).sum()), 'modified Hartung-Knapp, FDR < 0.05 + filters': int((m.filters & (m.q_mhk < 0.05)).sum()),
                 'robust genes with modified-HK P < 0.05': int((m.robust & (m.p_mhk < 0.05)).sum()), 'with P < 0.01': int((m.robust & (m.p_mhk < 0.01)).sum()), 'smallest modified-HK P': float('%.2g' % m.p_mhk.min()),
                 'smallest attainable FDR (modified HK)': float('%.2g' % m.q_mhk.min()), 'median I2 of the robust genes': round(m.I2[m.robust].median(), 2)})
    g = m[m.robust][['mu', 'z', 'q_dl', 'p_mhk', 'q_mhk', 'I2']].round(5); g.insert(0, 'axis', key); g.insert(1, 'gene_name', ec.NAMES.reindex(g.index)); g['leave_one_out_rounds_robust'] = rounds[g.index]; g['leave_one_out_rounds_same_sign'] = sign[g.index]; G.append(g)
R4 = pd.DataFrame(rows); R4.to_csv(f'{OUT}/Table_R4_robust_label_sensitivity.csv', index=False); GT = pd.concat(G); GT.to_csv(f'{OUT}/Table_R5_per_gene_stability.csv.gz')
pd.set_option('display.width', 250, 'display.max_colwidth', 60); print(R4.T.to_string(), flush=True)

# per-sample scores with the leave-one-out-stable core against the full robust sets
rows = []
for key, hist in [('A_nas', 'nas'), ('U_fib', 'stage')]:
    g = GT[GT.axis == key]; full = (list(g.index[g.z > 0]), list(g.index[g.z < 0])); core = g[g.leave_one_out_rounds_robust == 8]; cs = (list(core.index[core.z > 0]), list(core.index[core.z < 0]))
    for acc in C8:
        L, md = ec.lognorm(acc); Z = ec.zmat(L); a, b = ec.set_score(Z, *full), ec.set_score(Z, *cs); h = pd.Series(md.nas.values if hist == 'nas' else md.fib.values - 1, index=L.columns); k = (md.fib.values - 1) >= 0
        rows.append({'axis': AX[key], 'cohort': acc, 'genes: full / core': '%d / %d' % (len(g), len(core)), 'rho core vs full score': round(stats.spearmanr(a, b)[0], 3), 'rho with %s: full' % hist: round(stats.spearmanr(a[k], h[k])[0], 2), 'rho with %s: core' % hist: round(stats.spearmanr(b[k], h[k])[0], 2)})
R6 = pd.DataFrame(rows); R6.to_csv(f'{OUT}/Table_R6_core_vs_full_scores.csv', index=False); print(R6.fillna('').to_string(index=False)); print('DONE')
