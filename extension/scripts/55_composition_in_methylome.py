"""55 — Replication in a third epigenomic layer with advanced fibrosis: DNA methylation in 341 livers (GSE180474, EPIC array).

The cohort compares livers without fibrosis (217) with advanced fibrosis (stage 3, 3-4 or 4; 124). It has no NAS, so only the
fibrosis contrast of the two-axis design can be repeated:
    U   M-value of a CpG ~ sex + age + BMI + advanced fibrosis
    A   M-value of a CpG ~ sex + age + BMI + cell-type scores + advanced fibrosis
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


# ---------- matrix (cached as float32) ----------
if not os.path.exists(f'{CACHE}/beta.npy'):
    with gzip.open(MAT, 'rt') as f: head = f.readline().rstrip('\n').split(',')
    cols = [c.strip('"') for c in head]; use = [0] + [i for i, c in enumerate(cols) if i > 0 and not c.startswith('Detection')]; ids, blocks = [], []
    for ch in pd.read_csv(MAT, usecols=use, chunksize=60000, index_col=0, dtype={0: str}): ids += list(ch.index); blocks.append(ch.values.astype(np.float32)); print('read', len(ids), flush=True)
    np.save(f'{CACHE}/beta.npy', np.vstack(blocks)); pd.Series(ids).to_csv(f'{CACHE}/probes.csv', index=False, header=False); pd.Series([cols[i] for i in use[1:]]).to_csv(f'{CACHE}/columns.csv', index=False, header=False)
Bm = np.load(f'{CACHE}/beta.npy', mmap_mode='r'); probes = pd.read_csv(f'{CACHE}/probes.csv', header=None)[0].values; columns = pd.read_csv(f'{CACHE}/columns.csv', header=None)[0].values
man = pd.read_csv(MANI, sep='\t', usecols=['CpG_chrm', 'CpG_beg', 'Probe_ID']).drop_duplicates('Probe_ID').set_index('Probe_ID').reindex(probes); m = pd.read_csv(SAMP); assert len(m) == len(columns)

# ---------- sample order check ----------
xi = np.where((man.CpG_chrm == 'chrX').values & np.array([p.startswith('cg') for p in probes]))[0]; xb = np.asarray(Bm[xi]); xmid = np.nanmean((xb > 0.25) & (xb < 0.75), axis=0); pred = np.where(xmid > np.median(xmid[m.Sex == 'Female']) / 2 + np.median(xmid[m.Sex == 'Male']) / 2, 'Female', 'Male')
chip_matrix = pd.Series([c.split('_')[0] for c in columns]); same_blocks = (chip_matrix.groupby(m['chip id'].values).nunique() == 1).mean()
ME0 = pd.DataFrame([{'samples': len(m), 'sex from X-chromosome probes agrees with the series record (%)': round(100 * (pred == m.Sex.values).mean(), 1), 'chip ids of the record that map to one array barcode (%)': round(100 * same_blocks, 1)}]); ME0.to_csv(f'{OUT}/Table_ME0_sample_check.csv', index=False); print(ME0.T.to_string(), flush=True)

# ---------- probes, individuals ----------
auto = man.CpG_chrm.isin([f'chr{i}' for i in range(1, 23)]).values & np.array([p.startswith('cg') for p in probes]); idx = np.where(auto)[0]; B = np.asarray(Bm[idx], dtype=np.float32); ok = ~np.isnan(B).any(axis=1); B = B[ok]; idx = idx[ok]
Mv = np.log2(np.clip(B, 0.005, 0.995) / (1 - np.clip(B, 0.005, 0.995))); del B; sd = Mv.std(axis=1); keep = sd >= np.quantile(sd, 0.25); Mv = Mv[keep]; idx = idx[keep]      # the least variable quarter of the CpGs carries no signal
ind = m['individual id'].astype(str).values; uniq = pd.unique(ind); W = np.zeros((len(ind), len(uniq)), np.float32)
for j, u in enumerate(uniq): k = ind == u; W[k, j] = 1 / k.sum()
Mv = Mv @ W; mi = m.groupby(m['individual id'].astype(str), sort=False).first().loc[uniq]; adv = (mi['disease state'] != 'Grade0').astype(float).values
PK = man.iloc[idx].copy(); PK.columns = ['chr', 'pos']; PK['pos'] = PK.pos.astype(int); print('individuals', len(uniq), '| advanced fibrosis', int(adv.sum()), '| CpGs', len(PK), flush=True)

# ---------- cell-type marker CpGs ----------
A = pd.read_csv(BED, sep='\t', header=None, names=['chr', 'start', 'end', 'name', 'types']).dropna(subset=['types']); one = A[~A.types.str.contains(',')]; ct = np.array([''] * len(PK), dtype=object)
for ch, ii in PK.groupby('chr').indices.items():
    a = one[one.chr == ch].sort_values('start')
    if not len(a): continue
    p = PK.pos.values[ii]; i = np.searchsorted(a.start.values, p, side='right') - 1; okk = (i >= 0) & (a.end.values[np.maximum(i, 0)] >= p); ct[ii[okk]] = a.types.values[i[okk]]
PK['cell_type'] = ct; Zs = (Mv - Mv.mean(1, keepdims=True)) / Mv.std(1, keepdims=True); S = pd.DataFrame({c: Zs[ct == c].mean(0) for c in sorted(set(ct) - {''}) if (ct == c).sum() >= 100}); del Zs
ME5 = pd.DataFrame([{'cell type': c, 'marker CpGs': int((ct == c).sum()), 'difference advanced minus none (SD of the score)': round((S[c][adv == 1].mean() - S[c][adv == 0].mean()) / S[c].std(), 2), 'Mann-Whitney P': stats.mannwhitneyu(S[c][adv == 1], S[c][adv == 0]).pvalue} for c in S]); ME5.to_csv(f'{OUT}/Table_ME5_cell_type_scores.csv', index=False); print(ME5.to_string(index=False), flush=True)

# ---------- models, in blocks ----------
base = pd.DataFrame({'const': 1.0, 'male': (mi.Sex == 'Male').astype(float).values, 'age': mi.age.astype(float).values, 'bmi': mi.bmi.astype(float).fillna(mi.bmi.astype(float).median()).values}); dU = base.assign(adv=adv); dA = base.copy()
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
ME2 = pd.DataFrame([{'CpGs with P < 0.001 without adjustment': int(g.sum()), 'median ratio adjusted / unadjusted effect': round(float(np.median(ratio)), 3), 'bootstrap 95% interval over CpGs': '%.3f to %.3f' % tuple(np.percentile(bt, [2.5, 97.5])), 'median attenuation (%)': round(100 * (1 - np.median(ratio))),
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
