"""55 — Replication in a third epigenomic layer with advanced fibrosis: DNA methylation in 341 livers (GSE180474, EPIC array).

The cohort compares livers without fibrosis (217) with advanced fibrosis (stage 3, 3-4 or 4; 124). It has no NAS, so only the
fibrosis contrast of the two-axis design can be repeated:
    U   M-value of a CpG ~ sex + age + BMI + array + advanced fibrosis
    A   M-value of a CpG ~ sex + age + BMI + array + cell-type scores + advanced fibrosis
Quality control and the array effect are in ext_meth.py (detection P, sample filter, probe mask).
Cell-type scores: mean M-value of the CpGs that lie in regions accessible in exactly one cell type of a liver single-nucleus
multiome (GSE296875), one score per cell type; these marker CpGs are fitted and not tested. CpG coordinates (hg38) come from the
Infinium annotation of Zhou et al. (github.com/zhou-lab/InfiniumAnnotationV1).
    (1) CpGs associated with advanced fibrosis before and after the cell-type scores, and the attenuation per CpG;
    (2) promoter methylation per gene (CpGs at TSS +/- 1 kb) against the RNA composition axis of the primary model
        (a negative relation is expected: promoters lose methylation where expression rises).
Sample order: the series lists the samples in the order of the columns of the processed matrix; this is checked with the sex
predicted from the X-chromosome probes and with the array (chip) blocks of eight.
Samples of the same individual are averaged.

Usage: python 55_composition_in_methylome.py <GSE180474_MatrixProcessed.csv.gz> <GSE180474_samples.csv> <EPIC.hg38.manifest.tsv.gz>
              <GSE296875_peaks_celltype.bed.gz> <primary Table_D1> <cache_dir> <outdir>
Output: Table_ME1_counts.csv, Table_ME2_attenuation.csv, Table_ME3_promoter_per_gene.csv, Table_ME4_agreement_with_RNA.csv, Table_ME5_cell_type_scores.csv, Table_ME0_sample_check.csv
"""
import os, sys, gzip, warnings
import numpy as np, pandas as pd
from scipy import stats, special
import pyannotables as pa
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext_meth import load
warnings.filterwarnings('ignore')

MAT, SAMP, MANI, BED, D1, CACHE, OUT = sys.argv[1:8]; os.makedirs(OUT, exist_ok=True); os.makedirs(CACHE, exist_ok=True); rng = np.random.default_rng(20261204); G = pd.read_csv(D1, index_col=0)


def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p); q = np.full(p.shape, np.nan); o = np.argsort(p[ok]); r = p[ok][o] * ok.sum() / (np.arange(ok.sum()) + 1); r = np.minimum.accumulate(r[::-1])[::-1]; t = np.empty(ok.sum()); t[o] = np.minimum(r, 1); q[ok] = t; return q


def trigamma_inv(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        d = special.polygamma(1, y) * (1 - special.polygamma(1, y) / x) / special.polygamma(2, y); y += d
        if abs(d / y) < 1e-8: break
    return y


# ---------- data with quality control (ext_meth.load) ----------
D = load(SAMP, MANI, BED, CACHE, MAT); Mv, PK, ct, mi, adv, uniq = D['Mv'], D['PK'], D['ct'], D['mi'], D['adv'], D['uniq']; ME0 = pd.DataFrame([D['qc']]); ME0.to_csv(f'{OUT}/Table_ME0_sample_check.csv', index=False); print(ME0.T.to_string(), flush=True)
PK['cell_type'] = ct; Zs = (Mv - Mv.mean(1, keepdims=True)) / Mv.std(1, keepdims=True); S = pd.DataFrame({c: Zs[ct == c].mean(0) for c in sorted(set(ct) - {''}) if (ct == c).sum() >= 100}); del Zs
ME5 = pd.DataFrame([{'cell type': c, 'marker CpGs': int((ct == c).sum()), 'difference advanced minus none (SD of the score)': round((S[c][adv == 1].mean() - S[c][adv == 0].mean()) / S[c].std(), 2), 'Mann-Whitney P': stats.mannwhitneyu(S[c][adv == 1], S[c][adv == 0]).pvalue} for c in S]); ME5.to_csv(f'{OUT}/Table_ME5_cell_type_scores.csv', index=False); print(ME5.to_string(index=False), flush=True)

# ---------- models, in blocks ----------
base = pd.DataFrame(D['base'], columns=['const', 'male', 'age', 'bmi'] + ['array%d' % i for i in range(D['base'].shape[1] - 4)]); dU = base.assign(adv=adv); dA = base.copy()
for c in S: dA[c] = S[c].values
dA['adv'] = adv


def fit(Dm):
    X = Dm.values.astype(float); XtXi = np.linalg.pinv(X.T @ X); H = XtXi @ X.T; j = Dm.shape[1] - 1; df = X.shape[0] - np.linalg.matrix_rank(X); beta = np.empty(len(Mv)); s2 = np.empty(len(Mv))
    for a in range(0, len(Mv), 50000):
        Y = Mv[a:a + 50000].T.astype(float); Bc = H @ Y; beta[a:a + 50000] = Bc[j]; s2[a:a + 50000] = ((Y - X @ Bc) ** 2).sum(0) / df
    e = np.log(s2) - special.digamma(df / 2) + np.log(df / 2); ev = e.var(ddof=1) - special.polygamma(1, df / 2); d0 = 2 * trigamma_inv(ev) if ev > 0 else 1e6; s02 = np.exp(e.mean() + special.digamma(d0 / 2) - np.log(d0 / 2)) if ev > 0 else np.exp(e.mean())
    sp = (d0 * s02 + df * s2) / (d0 + df); t = beta / np.sqrt(sp * XtXi[j, j]); return beta, t, 2 * stats.t.sf(np.abs(t), d0 + df)


bU, tU, pU = fit(dU); bA, tA, pA = fit(dA); T = ct == ''; qU, qA = bh(pU[T]), bh(pA[T])
ME1 = pd.DataFrame([{'model': nm, 'CpGs tested': int(T.sum()), 'FDR < 0.05': int((q < 0.05).sum()), 'gain of methylation': int(((q < 0.05) & (t[T] > 0)).sum()), 'loss of methylation': int(((q < 0.05) & (t[T] < 0)).sum()), 'P < 0.001': int((p[T] < 1e-3).sum())} for nm, q, t, p in [('not adjusted', qU, tU, pU), ('cell-type-adjusted', qA, tA, pA)]]); ME1.to_csv(f'{OUT}/Table_ME1_counts.csv', index=False)
g = T & (pU < 1e-3); ratio = bA[g] / bU[g]; bt = [np.median(rng.choice(ratio, len(ratio))) for _ in range(1000)]
gs = rng.choice(np.where(g)[0], min(20000, int(g.sum())), replace=False); Yg = Mv[gs].T.astype(float); XU, XA = dU.values.astype(float), dA.values.astype(float); pb = []
for _ in range(300):   # individuals resampled, a fixed random set of 20,000 of those CpGs
    i_ = rng.integers(0, len(Yg), len(Yg)); bu = (np.linalg.pinv(XU[i_]) @ Yg[i_])[-1]; ba = (np.linalg.pinv(XA[i_]) @ Yg[i_])[-1]; pb.append(np.median(ba / bu))
ME2 = pd.DataFrame([{'CpGs with P < 0.001 without adjustment': int(g.sum()), 'median ratio adjusted / unadjusted effect': round(float(np.median(ratio)), 3), 'bootstrap 95% interval over CpGs': '%.3f to %.3f' % tuple(np.percentile(bt, [2.5, 97.5])), 'bootstrap 95% interval over individuals (20,000 CpGs)': '%.3f to %.3f' % tuple(np.percentile(pb, [2.5, 97.5])), 'median attenuation (%)': round(100 * (1 - np.median(ratio))),
                     'CpGs with more than half of the effect left (%)': round(100 * (ratio > 0.5).mean(), 1), 'still P < 0.001 after adjustment': int((pA[g] < 1e-3).sum())}]); ME2.to_csv(f'{OUT}/Table_ME2_attenuation.csv', index=False); pd.set_option('display.width', 250, 'display.max_colwidth', 70); print(ME1.to_string(index=False)); print(ME2.T.to_string(), flush=True)

# ---------- promoters against the RNA composition axis ----------
gt = pa.tables()['homo_sapiens-GRCh38-ensembl100']; gt = pd.DataFrame({'gene_id': gt.index, 'chr': 'chr' + gt.Chromosome.astype(str).values, 'start': gt.Start.values, 'end': gt.End.values, 'strand': gt.Strand.astype(str).values}).drop_duplicates('gene_id'); gt['tss'] = np.where(gt.strand.isin(['1', '+', '1.0']), gt.start, gt.end); gt = gt[gt.gene_id.isin(G.index)]
rows = {}; pos_all = PK.pos.values
for ch, ii in PK.groupby('chr').indices.items():
    ii = ii[T[ii]]; o = np.argsort(pos_all[ii]); ii = ii[o]; p = pos_all[ii]
    for gid, tss in zip(gt.gene_id[gt.chr == ch].values, gt.tss[gt.chr == ch].values):
        a, b = np.searchsorted(p, tss - 1000), np.searchsorted(p, tss + 1000, side='right')
        if b > a: rows[gid] = (b - a, tU[ii[a:b]].mean(), tA[ii[a:b]].mean())
ME3 = pd.DataFrame(rows, index=['promoter CpGs', 'promoter advanced fibrosis, not adjusted | mean t', 'promoter advanced fibrosis, adjusted | mean t']).T; ME3.insert(0, 'gene_name', G.gene_name.reindex(ME3.index))
for a_ in ['U_fib', 'A_fib']: ME3[f'RNA {a_} z'] = G[a_ + '_z'].reindex(ME3.index); ME3[f'RNA {a_} robust'] = G[a_ + '_robust'].reindex(ME3.index)
ME3.round(4).to_csv(f'{OUT}/Table_ME3_promoter_per_gene.csv'); rows = []
for c_, ax, lab in [('promoter advanced fibrosis, not adjusted | mean t', 'U_fib', 'fibrosis, not adjusted (composition)'), ('promoter advanced fibrosis, adjusted | mean t', 'U_fib', 'fibrosis, not adjusted (composition)'), ('promoter advanced fibrosis, adjusted | mean t', 'A_fib', 'fibrosis, composition-adjusted')]:
    d = ME3.dropna(subset=[c_, f'RNA {ax} z']); rho, p = stats.spearmanr(d[c_].astype(float), d[f'RNA {ax} z']); r_ = d[d[f'RNA {ax} robust'].astype(bool)]; opp = int((np.sign(r_[c_].astype(float)) == -np.sign(r_[f'RNA {ax} z'])).sum())
    rows.append({'promoter methylation': c_.split(' | ')[0], 'RNA axis (primary model)': lab, 'genes with promoter CpGs': len(d), 'Spearman rho': round(rho, 3), 'P': p, 'robust RNA genes with promoter CpGs': len(r_), 'opposite direction, as expected (%)': round(100 * opp / max(len(r_), 1), 1), 'sign test P': stats.binomtest(opp, len(r_)).pvalue if len(r_) else np.nan})
ME4 = pd.DataFrame(rows); ME4.to_csv(f'{OUT}/Table_ME4_agreement_with_RNA.csv', index=False); print(ME4.to_string(index=False)); print('DONE')
