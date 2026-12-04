"""55c — Figure for step 55: cell-type methylation scores per individual by fibrosis group, and promoter methylation against RNA.

Usage: python 55c_methylome_figure.py <samples.csv> <manifest> <bed> <cache_dir> <b55 dir with Table_ME3 and Table_ME6>
Output: Fig_methylome_composition.png, Table_ME7_scores_per_individual.csv
"""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
SAMP, MANI, BED, CACHE, OUT = sys.argv[1:6]; rng = np.random.default_rng(1)
plt.rcParams.update({'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'savefig.dpi': 400, 'savefig.bbox': 'tight', 'font.family': 'DejaVu Sans'})
# Methods:
# 1. Beta values of GSE180474 (EPIC array) were converted to M-values; autosomal CpGs without missing values, the least variable quarter removed.
# 2. Samples of the same individual were averaged (325 individuals).
# 3. Each cell-type score is the mean standardised M-value of the CpGs inside regions accessible in exactly one cell type of a liver single-nucleus multiome (GSE296875).
# 4. Panels A: one point per individual, bold tick at the median; P from a Spearman correlation of the score with the ordered fibrosis group.
# 5. Panel B: per gene, mean moderated t of promoter CpGs (TSS +/- 1 kb) for advanced fibrosis against the RNA meta-analysis z of the unadjusted fibrosis effect; line is a least-squares fit.
# 6. Panel C: median ratio of the fibrosis effect with and without each set of scores in the model, over CpGs with P < 0.001 without adjustment.
Bm = np.load(f'{CACHE}/beta.npy', mmap_mode='r'); probes = pd.read_csv(f'{CACHE}/probes.csv', header=None)[0].values; m = pd.read_csv(SAMP)
man = pd.read_csv(MANI, sep='\t', usecols=['CpG_chrm', 'CpG_beg', 'Probe_ID']).drop_duplicates('Probe_ID').set_index('Probe_ID').reindex(probes)
auto = man.CpG_chrm.isin([f'chr{i}' for i in range(1, 23)]).values & np.array([p.startswith('cg') for p in probes]); idx = np.where(auto)[0]; B = np.asarray(Bm[idx], dtype=np.float32); ok = ~np.isnan(B).any(axis=1); B = B[ok]; idx = idx[ok]
Mv = np.log2(np.clip(B, 0.005, 0.995) / (1 - np.clip(B, 0.005, 0.995))); del B; sd = Mv.std(axis=1); keep = sd >= np.quantile(sd, 0.25); Mv = Mv[keep]; idx = idx[keep]
ind = m['individual id'].astype(str).values; uniq = pd.unique(ind); W = np.zeros((len(ind), len(uniq)), np.float32)
for j, u in enumerate(uniq): k = ind == u; W[k, j] = 1 / k.sum()
Mv = Mv @ W; mi = m.groupby(m['individual id'].astype(str), sort=False).first().loc[uniq]
PK = man.iloc[idx].copy(); PK.columns = ['chr', 'pos']; PK['pos'] = PK.pos.astype(int)
A = pd.read_csv(BED, sep='\t', header=None, names=['chr', 'start', 'end', 'name', 'types']).dropna(subset=['types']); one = A[~A.types.str.contains(',')]; ct = np.array([''] * len(PK), dtype=object)
for ch, ii in PK.groupby('chr').indices.items():
    a = one[one.chr == ch].sort_values('start')
    if not len(a): continue
    p = PK.pos.values[ii]; i = np.searchsorted(a.start.values, p, side='right') - 1; okk = (i >= 0) & (a.end.values[np.maximum(i, 0)] >= p); ct[ii[okk]] = a.types.values[i[okk]]
types = [c for c in sorted(set(ct) - {''}) if (ct == c).sum() >= 100]; S = pd.DataFrame({c: ((Mv[ct == c] - Mv[ct == c].mean(1, keepdims=True)) / Mv[ct == c].std(1, keepdims=True)).mean(0) for c in types}, index=uniq)
grp = mi['disease state'].map({'Grade0': 'F0', 'Grade3': 'F3', 'Grade34': 'F3-4', 'Grade4': 'F4'}).values; order = ['F0', 'F3', 'F3-4', 'F4']; S.assign(fibrosis=grp).round(4).to_csv(f'{OUT}/Table_ME7_scores_per_individual.csv')
fig = plt.figure(figsize=(7.2, 7.0)); go = fig.add_gridspec(2, 1, height_ratios=[2.1, 1.15], hspace=0.42); gs = go[0].subgridspec(2, 3, hspace=0.85, wspace=0.6); gb = go[1].subgridspec(1, 2, width_ratios=[1, 0.72], wspace=1.05); col = {'F0': '#8c8c8c', 'F3': '#e6a23c', 'F3-4': '#d9622b', 'F4': '#a3221c'}
for k, c in enumerate(types):
    ax = fig.add_subplot(gs[k // 3, k % 3])
    for j, g in enumerate(order):
        v = S[c].values[grp == g]; ax.scatter(j + rng.uniform(-0.22, 0.22, len(v)), v, s=4, color=col[g], alpha=0.55, lw=0); ax.plot([j - 0.3, j + 0.3], [np.median(v)] * 2, color='k', lw=1.6)
    rho, p = stats.spearmanr(pd.Series(grp).map({g: j for j, g in enumerate(order)}), S[c].values); ax.set_xticks(range(4)); ax.set_xticklabels([f'{g}\n{(grp == g).sum()}' for g in order]); ax.set_title(f'{c} ({(ct == c).sum():,} CpGs)\nrho = {rho:.2f}, P = {p:.1e}', loc='left'); ax.set_ylabel('Methylation score')
    if k == 0: ax.text(-0.38, 1.25, 'A', transform=ax.transAxes, fontsize=10, fontweight='bold')
ME3 = pd.read_csv(f'{OUT}/Table_ME3_promoter_per_gene.csv', index_col=0).dropna(subset=['promoter advanced fibrosis, not adjusted | mean t', 'RNA U_fib z']); ax = fig.add_subplot(gb[0]); x = ME3['RNA U_fib z'].values; y = ME3['promoter advanced fibrosis, not adjusted | mean t'].values; rob = ME3['RNA U_fib robust'].astype(bool).values
ax.scatter(x[~rob], y[~rob], s=2, color='#bdbdbd', alpha=0.4, lw=0, label=f'other genes ({(~rob).sum():,})', rasterized=True); ax.scatter(x[rob], y[rob], s=4, color='#a3221c', alpha=0.7, lw=0, label=f'robust in RNA ({rob.sum():,})', rasterized=True); b = np.polyfit(x, y, 1); xx = np.linspace(x.min(), x.max(), 50); ax.plot(xx, np.polyval(b, xx), color='k', lw=1)
rho, p = stats.spearmanr(x, y); ax.axhline(0, color='k', lw=0.4); ax.axvline(0, color='k', lw=0.4); ax.set_xlabel('RNA, fibrosis effect not adjusted (meta-analysis z)'); ax.set_ylabel('Promoter methylation, advanced\nfibrosis (mean moderated t)'); ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=2, columnspacing=0.8, title=f'All genes: rho = {rho:.2f}, P = {p:.1e}', title_fontsize=7, alignment='left', markerscale=2, handletextpad=0.2, borderaxespad=0.1); ax.text(-0.28, 1.2, 'B', transform=ax.transAxes, fontsize=10, fontweight='bold')
ME6 = pd.read_csv(f'{OUT}/Table_ME6_score_specificity.csv'); ax = fig.add_subplot(gb[1]); lab = ME6.iloc[:, 0].str.replace(' score alone', ' alone').str.replace(r' \(median.*', '', regex=True).str.replace('first principal component of other CpGs', 'PC1 of other CpGs').str.replace('first six principal components of other CpGs', 'PC1-6 of other CpGs').values; val = ME6.iloc[:, 1].astype(str).str.split(' ').str[0].astype(float).values; o = np.argsort(val)[::-1]
ax.barh(range(len(o)), val[o], color=['#a3221c' if 'six cell' in lab[i] else '#8c8c8c' if 'random' in lab[i] or 'PC' in lab[i] else '#e6a23c' for i in o], height=0.65); ax.set_yticks(range(len(o))); ax.set_yticklabels(lab[o]); ax.set_xlabel('Fibrosis effect left after adjustment\n(median ratio adjusted / unadjusted)'); ax.set_xlim(0, 1)
for j, i in enumerate(o): ax.text(max(val[i], 0) + 0.02, j, f'{val[i]:.2f}', va='center', fontsize=7)
ax.text(-0.95, 1.2, 'C', transform=ax.transAxes, fontsize=10, fontweight='bold'); fig.savefig(f'{OUT}/Fig_methylome_composition.png'); plt.close(fig); print('DONE')
