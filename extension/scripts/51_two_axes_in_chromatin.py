"""51 — The two-axis analysis at chromatin level: H3K27ac in 99 liver biopsies (GSE267119, CUT&RUN, taken at bariatric surgery).

Same design as the primary model of RNA (step 44) and of the proteomes (step 47), per peak, with a moderated linear model on log2 CPM:
    U   peak ~ sex + fibrosis stage + NAS
    A   peak ~ sex + cell-type scores + fibrosis stage + NAS
Cell-type scores: mean z of the H3K27ac peaks that overlap regions accessible in exactly one cell type of a liver single-nucleus
multiome (GSE296875: hepatocytes, mesenchymal, LSEC, Kupffer, NK-T, cholangiocytes). Those marker peaks are fitted and not tested.
    (1) peaks associated with stage and with NAS before and after the cell-type scores;
    (2) attenuation per peak (adjusted / unadjusted effect) for the peaks with P < 0.01 without adjustment, as in step 48 for RNA;
    (3) promoter acetylation per gene (peaks at TSS +/- 1 kb) against the RNA axes of the primary model.
NAS here is steatosis + ballooning + lobular inflammation as deposited. Stage: 71 F0, 15 F1, 9 F2, 4 F3.

Usage: python 51_two_axes_in_chromatin.py <GSE267119 counts.txt.gz> <h3k27ac_meta.pkl> <GSE296875_peaks_celltype.bed.gz> <primary Table_D1> <outdir>
Output: Table_K1c_counts.csv, Table_K2c_attenuation.csv, Table_K3c_promoter_per_gene.csv, Table_K4c_agreement_with_RNA.csv, Table_K5c_cell_type_scores.csv, Table_K6c_attenuation_by_fibrosis_range.csv
"""
import os, sys, gzip, warnings
import numpy as np, pandas as pd
from scipy import stats, special
import pyannotables as pa
warnings.filterwarnings('ignore')

CNT, META, BED, D1, OUT = sys.argv[1:6]; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(20261204); G = pd.read_csv(D1, index_col=0)


def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p); q = np.full(p.shape, np.nan); o = np.argsort(p[ok]); r = p[ok][o] * ok.sum() / (np.arange(ok.sum()) + 1); r = np.minimum.accumulate(r[::-1])[::-1]; t = np.empty(ok.sum()); t[o] = np.minimum(r, 1); q[ok] = t; return q


def trigamma_inv(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        d = special.polygamma(1, y) * (1 - special.polygamma(1, y) / x) / special.polygamma(2, y); y += d
        if abs(d / y) < 1e-8: break
    return y


def moderated(L, Dm, want):
    Dv = Dm.values.astype(float); Y = L.values.T; XtXi = np.linalg.pinv(Dv.T @ Dv); B = XtXi @ Dv.T @ Y; df = Y.shape[0] - np.linalg.matrix_rank(Dv); s2 = ((Y - Dv @ B) ** 2).sum(0) / df
    e = np.log(s2) - special.digamma(df / 2) + np.log(df / 2); ev = e.var(ddof=1) - special.polygamma(1, df / 2)
    if ev > 0: d0 = 2 * trigamma_inv(ev); s02 = np.exp(e.mean() + special.digamma(d0 / 2) - np.log(d0 / 2)); sp = (d0 * s02 + df * s2) / (d0 + df); dft = d0 + df
    else: sp = np.full_like(s2, np.exp(e.mean())); dft = 1e6
    out = {}
    for w in want:
        j = list(Dm.columns).index(w); t = B[j] / np.sqrt(sp * XtXi[j, j]); out[w] = pd.DataFrame({'beta': B[j], 't': t, 'P': 2 * stats.t.sf(np.abs(t), dft)}, index=L.index)
    return out


with gzip.open(CNT, 'rt') as f: cols = [c.strip('"') for c in f.readline().split()]
X = pd.read_csv(CNT, sep=' ', skiprows=1, header=None, index_col=0); X.columns = cols; X.index = X.index.str.strip('"'); m = pd.read_pickle(META).reindex(cols)
nas = m[['steatosis', 'balloning', 'lobular inflammation']].astype(float).sum(axis=1); fib = m['fibrosis nas_tidy'].astype(float); X = X[(X >= 10).mean(axis=1) >= 0.5]; lg = np.log(X.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); L = np.log2(X / sf + 1)
c = L.index.str.extract(r'^(chr[^:]+):(\d+)-(\d+)$'); PK = pd.DataFrame({'chr': c[0].values, 'start': c[1].astype(int).values, 'end': c[2].astype(int).values}, index=L.index)

# ---------- cell-type marker peaks ----------
A = pd.read_csv(BED, sep='\t', header=None, names=['chr', 'start', 'end', 'name', 'types']).dropna(subset=['types']); one = A[~A.types.str.contains(',')]; PK['cell_type'] = ''
for ch, pk in PK.groupby('chr'):
    a = one[one.chr == ch].sort_values('start')
    if not len(a): continue
    i = np.searchsorted(a.start.values, pk.end.values) - 1; ok = (i >= 0) & (a.end.values[np.maximum(i, 0)] >= pk.start.values); PK.loc[pk.index[ok], 'cell_type'] = a.types.values[i[ok]]
Z = ((L.T - L.mean(axis=1)) / L.std(axis=1)).T; S = pd.DataFrame({ct: Z.loc[PK.index[PK.cell_type == ct]].mean() for ct in sorted(set(PK.cell_type) - {''}) if (PK.cell_type == ct).sum() >= 30})
K5 = pd.DataFrame([{'cell type': ct, 'marker peaks': int((PK.cell_type == ct).sum()), 'rho with stage': '%.2f (P %.2g)' % stats.spearmanr(S[ct], fib), 'rho with NAS': '%.2f (P %.2g)' % stats.spearmanr(S[ct], nas)} for ct in S]); K5.to_csv(f'{OUT}/Table_K5c_cell_type_scores.csv', index=False)
tested = PK.index[PK.cell_type == '']; print('samples', len(cols), '| peaks', len(L), '| marker peaks', int((PK.cell_type != '').sum()), '| tested', len(tested), flush=True); print(K5.to_string(index=False), flush=True)

# ---------- models ----------
base = pd.DataFrame({'const': 1.0, 'male': (m.Sex == 'M').astype(float).values, 'fib': fib.values, 'nas': nas.values}, index=cols); fU = moderated(L, base, ['fib', 'nas']); dA = base[['const', 'male']].copy()
for ct in S: dA[ct] = S[ct].values
dA['fib'] = fib.values; dA['nas'] = nas.values; fA = moderated(L, dA, ['fib', 'nas']); rows, att = [], []
for k, lab in [('fib', 'fibrosis stage'), ('nas', 'NAS')]:
    u, a = fU[k].loc[tested], fA[k].loc[tested]; PK.loc[tested, f'{lab}, not adjusted | t'] = u.t; PK.loc[tested, f'{lab}, not adjusted | FDR'] = bh(u.P.values); PK.loc[tested, f'{lab}, adjusted | t'] = a.t; PK.loc[tested, f'{lab}, adjusted | FDR'] = bh(a.P.values)
    for nm, f_ in [('not adjusted', u), ('cell-type-adjusted', a)]: q = bh(f_.P.values); rows.append({'contrast': lab, 'model': nm, 'peaks tested': len(f_), 'FDR < 0.05': int((q < 0.05).sum()), 'gained': int(((q < 0.05) & (f_.t > 0)).sum()), 'lost': int(((q < 0.05) & (f_.t < 0)).sum()), 'P < 0.01': int((f_.P < 0.01).sum())})
    g = u.index[u.P < 0.01]; ratio = a.beta[g] / u.beta[g]; bt = [np.median(rng.choice(ratio.values, len(ratio))) for _ in range(2000)]
    Yg = L.loc[g].values.T; XU, XA = base.values.astype(float), dA.values.astype(float); jU, jA = list(base.columns).index(k), list(dA.columns).index(k); pb = []
    for _ in range(500):   # patients resampled, peak set fixed: the uncertainty that comes from which patients are in the cohort
        i_ = rng.integers(0, len(Yg), len(Yg)); bu = (np.linalg.pinv(XU[i_]) @ Yg[i_])[jU]; ba = (np.linalg.pinv(XA[i_]) @ Yg[i_])[jA]; pb.append(np.median(ba / bu))
    att.append({'peaks with P < 0.01 without adjustment': lab, 'n': len(g), 'median ratio adjusted / unadjusted effect': round(ratio.median(), 3), 'bootstrap 95% interval over peaks': '%.3f to %.3f' % tuple(np.percentile(bt, [2.5, 97.5])), 'bootstrap 95% interval over patients': '%.3f to %.3f' % tuple(np.percentile(pb, [2.5, 97.5])), 'median attenuation (%)': round(100 * (1 - ratio.median())),
                'peaks with more than half of the effect left (%)': round(100 * (ratio > 0.5).mean(), 1), 'still P < 0.01 after adjustment': int((a.P[g] < 0.01).sum())})
K1 = pd.DataFrame(rows); K1.to_csv(f'{OUT}/Table_K1c_counts.csv', index=False); K2 = pd.DataFrame(att); K2.to_csv(f'{OUT}/Table_K2c_attenuation.csv', index=False); pd.set_option('display.width', 250, 'display.max_colwidth', 70); print(K1.to_string(index=False)); print(K2.T.to_string(), flush=True)

# ---------- attenuation by range of fibrosis ----------
# The cohort is 71 F0, 15 F1, 9 F2, 4 F3 and no F4: this table says how the attenuation changes with the range, not what happens in F3-F4. The models are refitted in the patients up to F2 and up to F1. Two peak sets: those
# selected in the subset itself (P < 0.01 without adjustment; in a subset with little signal many of them are chance findings,
# and a chance finding is not attenuated by any covariate) and those selected in the whole cohort (fixed set).
rr = []; full = {k: fU[k].loc[tested].index[fU[k].loc[tested].P < 0.01] for k in ('fib', 'nas')}
for lab_, keep_ in [('all stages', fib.values <= 9), ('up to F2', fib.values <= 2), ('F0 and F1', fib.values <= 1)]:
    Ls = L.loc[:, np.array(cols)[keep_]]; u_ = moderated(Ls, base[keep_], ['fib', 'nas']); a_ = moderated(Ls, dA[keep_], ['fib', 'nas']); u_ = {k: v.loc[tested] for k, v in u_.items()}; a_ = {k: v.loc[tested] for k, v in a_.items()}   # variance moderation on all peaks, as in Table_K1c; marker peaks are fitted and not tested
    for k, lab in [('fib', 'fibrosis stage'), ('nas', 'NAS')]:
        g_ = u_[k].index[u_[k].P < 0.01]; rr.append({'patients': lab_, 'n': int(keep_.sum()), 'contrast': lab, 'peaks with P < 0.01 in this subset': len(g_), 'expected by chance': round(0.01 * len(tested)), 'effect left, peaks selected in the subset': round(float((a_[k].beta[g_] / u_[k].beta[g_]).median()), 2),
                   'effect left, peaks selected in the whole cohort': round(float((a_[k].beta[full[k]] / u_[k].beta[full[k]]).median()), 2), 'FDR < 0.05 without adjustment': int((bh(u_[k].P.values) < 0.05).sum())})
K6 = pd.DataFrame(rr); K6.to_csv(f'{OUT}/Table_K6c_attenuation_by_fibrosis_range.csv', index=False); print(K6.to_string(index=False), flush=True)

# ---------- promoters against the RNA axes ----------
g = pa.tables()['homo_sapiens-GRCh38-ensembl100']; g = pd.DataFrame({'gene_id': g.index, 'chr': 'chr' + g.Chromosome.astype(str).values, 'start': g.Start.values, 'end': g.End.values, 'strand': g.Strand.astype(str).values}).drop_duplicates('gene_id'); g['tss'] = np.where(g.strand.isin(['1', '+', '1.0']), g.start, g.end); g = g[g.gene_id.isin(G.index)]
T = PK.loc[tested]; prom = {}
for ch, pk in T.groupby('chr'):
    gg = g[g.chr == ch]; ps, pe, pi = pk.start.values, pk.end.values, pk.index.values
    for gid, tss in zip(gg.gene_id.values, gg.tss.values):
        a = (ps <= tss + 1000) & (pe >= tss - 1000)
        if a.any(): prom[gid] = pi[a]
K3 = pd.DataFrame({'gene_name': G.gene_name.reindex(list(prom)), 'promoter peaks': [len(v) for v in prom.values()]}, index=list(prom))
for c_ in ['fibrosis stage, not adjusted | t', 'fibrosis stage, adjusted | t', 'NAS, not adjusted | t', 'NAS, adjusted | t']: K3['promoter ' + c_] = [T.loc[v, c_].mean() for v in prom.values()]
for a_ in ['U_fib', 'A_fib', 'U_nas', 'A_nas']: K3[f'RNA {a_} z'] = G[a_ + '_z'].reindex(K3.index); K3[f'RNA {a_} robust'] = G[a_ + '_robust'].reindex(K3.index)
K3.round(4).to_csv(f'{OUT}/Table_K3c_promoter_per_gene.csv'); rows = []
for c_, ax, lab in [('fibrosis stage, not adjusted', 'U_fib', 'fibrosis, not adjusted (composition)'), ('fibrosis stage, adjusted', 'A_fib', 'fibrosis, composition-adjusted'), ('NAS, not adjusted', 'U_nas', 'NAS, not adjusted'), ('NAS, adjusted', 'A_nas', 'NAS, composition-adjusted (activity)'), ('NAS, not adjusted', 'A_nas', 'NAS, composition-adjusted (activity)')]:
    d = K3.dropna(subset=[f'promoter {c_} | t', f'RNA {ax} z']); rho, p = stats.spearmanr(d[f'promoter {c_} | t'], d[f'RNA {ax} z']); r_ = d[d[f'RNA {ax} robust'].astype(bool)]; same = int((np.sign(r_[f'promoter {c_} | t']) == np.sign(r_[f'RNA {ax} z'])).sum())
    rows.append({'promoter H3K27ac': c_, 'RNA axis (primary model)': lab, 'genes with a promoter peak': len(d), 'Spearman rho': round(rho, 3), 'P': p, 'robust RNA genes with a promoter peak': len(r_), 'same direction (%)': round(100 * same / max(len(r_), 1), 1), 'sign test P': stats.binomtest(same, len(r_)).pvalue if len(r_) else np.nan})
K4 = pd.DataFrame(rows); K4.to_csv(f'{OUT}/Table_K4c_agreement_with_RNA.csv', index=False); print(K4.to_string(index=False)); print('DONE')
