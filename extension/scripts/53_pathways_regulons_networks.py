"""53 — Mechanism across layers: pathway enrichment, regulon activity and co-expression networks.

Layers (one statistic per gene each): RNA activity axis and RNA composition axis (primary model, 8 cohorts); liver protein, NAS
composition-adjusted (ATLAS) and NASH vs control composition-adjusted (Niu); promoter H3K27ac, NAS cell-type-adjusted; change after
bariatric surgery and after diet with NASH resolved (GSE83452, sign = change, so a reversal of an up programme is negative).
    (1) GSEA, pre-ranked, MSigDB Hallmark: classical enrichment score with the statistic as weight; null from 1,000 random gene
        sets of the same size; NES = ES / mean |null ES of the same sign|; BH FDR within a layer.
    (2) Regulon activity: CollecTRI (the curated successor of DoRothEA, signed interactions), univariate linear model of the gene
        statistic on the mode of regulation, per transcription factor with at least 10 targets in the layer; t of the slope.
    (3) Co-expression network beyond the activity genes: in each of the eight cohorts expression is residualised on sex, the six
        composition scores, the IEG score and the long-gene index (not on stage or NAS); the 4,000 genes with the largest mean
        residual variance are clustered (average linkage on 1 - mean correlation across cohorts, 25 clusters, modules of 30 genes
        or more). Module score (mean z of residuals) ~ stage + NAS per cohort, pooled with a random-effects model. Each module is
        annotated with Hallmark sets and regulons (Fisher), hub genes, and its mean change after surgery.

Usage: python 53_pathways_regulons_networks.py <repo_root> <geo_dir> <geo_series.pkl> <primary Table_D1> <Table_N2 ATLAS> <Table_N3 Niu>
              <Table_K3c promoters> <Table_RM3 reversal per gene> <hallmark.gmt> <CollecTRI_regulons.csv> <outdir>
Output: Table_G1_GSEA_hallmark_NES.csv, Table_G1b_GSEA_long.csv, Table_G2_regulon_activity_t.csv, Table_G3_network_modules.csv, Table_G4_network_module_genes.csv, Fig_pathways_across_layers.png
"""
import os, sys
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import linkage, fcluster
import pyannotables as pa
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import ext_common as ec

D1F, N2F, N3F, K3F, RMF, GMT, REG, OUT = sys.argv[4:12]; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(20261204)
D1 = pd.read_csv(D1F, index_col=0); Gn = D1.drop_duplicates('gene_name').set_index('gene_name'); N2 = pd.read_csv(N2F, index_col=0); N3 = pd.read_csv(N3F, index_col=0); K3 = pd.read_csv(K3F, index_col=0).dropna(subset=['gene_name']).drop_duplicates('gene_name').set_index('gene_name'); RM = pd.read_csv(RMF, index_col=0).dropna(subset=['gene_name']).drop_duplicates('gene_name').set_index('gene_name')
LAYERS = {'RNA, activity (NAS adj.)': Gn.A_nas_z, 'RNA, composition (stage)': Gn.U_fib_z, 'Protein ATLAS, NAS adj.': N2['composition-adjusted: NAS | t'], 'Protein Niu, NASH vs control adj.': N3['composition-adjusted: NASH vs control | t'], 'H3K27ac promoter, NAS adj.': K3['promoter NAS, adjusted | t'],
          'Change after surgery': RM['bariatric surgery, NASH resolved | t'], 'Change after diet, resolved': RM['diet, NASH resolved | t']}
LAYERS = {k: v.dropna()[~v.dropna().index.duplicated()] for k, v in LAYERS.items()}; SETS = {l.split('\t')[0].replace('HALLMARK_', ''): set(l.strip().split('\t')[2:]) for l in open(GMT)}


# ---------- (1) GSEA ----------
def es_of(w_sorted, hit):
    """hit: boolean matrix (sets x genes) in rank order; returns the signed maximal deviation of the running sum per row."""
    a = np.abs(w_sorted)[None, :] * hit; a = a / a.sum(1, keepdims=True); m = (~hit) / (~hit).sum(1, keepdims=True); run = np.cumsum(a - m, axis=1); mx, mn = run.max(1), run.min(1); return np.where(mx >= -mn, mx, mn)


rows = []
for lab, v in LAYERS.items():
    v = v.sort_values(ascending=False); genes = v.index.values; w = v.values; n = len(w); pos = pd.Series(np.arange(n), index=genes)
    for s, gs in SETS.items():
        ix = pos.reindex(list(gs)).dropna().astype(int).values
        if len(ix) < 15: continue
        hit = np.zeros((1, n), bool); hit[0, ix] = True; es = es_of(w, hit)[0]; H = np.zeros((1000, n), bool); r_ = np.argsort(rng.random((1000, n)), axis=1)[:, :len(ix)]; np.put_along_axis(H, r_, True, axis=1); null = es_of(w, H); same = null[np.sign(null) == np.sign(es)]
        nes = es / np.abs(same).mean() if len(same) else np.nan; p = (np.sum(np.abs(same) >= abs(es)) + 1) / (len(same) + 1); rows.append({'layer': lab, 'set': s, 'genes': len(ix), 'ES': es, 'NES': nes, 'P': p})
    print('GSEA', lab, n, flush=True)
GL = pd.DataFrame(rows); GL['FDR'] = GL.groupby('layer').P.transform(lambda p: ec.bh(p.values)); GL.round(4).to_csv(f'{OUT}/Table_G1b_GSEA_long.csv', index=False); NES = GL.pivot(index='set', columns='layer', values='NES')[list(LAYERS)]; FDR = GL.pivot(index='set', columns='layer', values='FDR')[list(LAYERS)]
NES.round(2).to_csv(f'{OUT}/Table_G1_GSEA_hallmark_NES.csv'); pd.set_option('display.width', 260, 'display.max_colwidth', 60, 'display.max_rows', 120)
key = NES.index[(FDR[['RNA, activity (NAS adj.)', 'RNA, composition (stage)']] < 0.05).any(axis=1)]; print(NES.loc[key].round(1).assign(**{'layers with FDR < 0.05': (FDR.loc[key] < 0.05).sum(1)}).sort_values('RNA, activity (NAS adj.)').to_string(), flush=True)

# ---------- (2) regulons ----------
reg = pd.read_csv(REG, usecols=['source', 'target', 'weight']); T = {}
for lab, v in LAYERS.items():
    r_ = {}
    for tf, d in reg[reg.target.isin(v.index)].groupby('source'):
        if len(d) < 10 or d.weight.std() == 0 and len(d) < 10: continue
        x = pd.Series(0.0, index=v.index); x[d.target.values] = d.weight.values; sl = stats.linregress(x.values, v.values); r_[tf] = sl.slope / sl.stderr
    T[lab] = pd.Series(r_)
G2 = pd.DataFrame(T); G2.round(2).to_csv(f'{OUT}/Table_G2_regulon_activity_t.csv'); a = G2['RNA, activity (NAS adj.)']; top = pd.concat([a.nlargest(12), a.nsmallest(8)]).index; print(G2.loc[top].round(1).to_string(), flush=True)

# ---------- (3) co-expression network on composition-adjusted residuals ----------
Tb = pa.tables()['homo_sapiens-GRCh38-ensembl100']; Tb = Tb[~Tb.index.duplicated()]; GLEN = (Tb['End'] - Tb['Start']).astype(float); RES, MD, DES = {}, {}, {}
for acc in ec.COHORTS:
    L, Z, md, cov = ec.design_covariates(acc); g = GLEN.reindex(Z.index).dropna(); md['lgi'] = (Z.loc[g.index[g >= g.quantile(.9)]].mean() - Z.loc[g.index[g <= g.quantile(.1)]].mean()).values
    Dm = pd.get_dummies(md[cov + list(ec.MARKERS) + ['ieg', 'lgi']], drop_first=True).astype(float); Dm.insert(0, 'const', 1.0); X = Dm.values; Y = L.values.T; Rr = Y - X @ (np.linalg.pinv(X.T @ X) @ X.T @ Y); RES[acc] = pd.DataFrame(Rr.T, index=L.index, columns=L.columns); MD[acc] = md; DES[acc] = X
common = sorted(set.intersection(*[set(r.index) for r in RES.values()])); var = sum(RES[c].loc[common].var(axis=1).rank(pct=True) for c in RES) / len(RES); top = var.nlargest(4000).index
Rm = sum(np.corrcoef(RES[c].loc[top].values).astype(np.float32) for c in RES) / len(RES); iu = np.triu_indices(len(top), 1); cl = pd.Series(fcluster(linkage((1 - Rm[iu]).astype(float), method='average'), 25, 'maxclust'), index=top); big = [c for c, n_ in cl.value_counts().items() if n_ >= 30]
print('network: genes common', len(common), '| clustered', len(top), '| modules with 30 genes or more', len(big), flush=True); names = ec.NAMES; rows, mg = [], []
bgn = set(names.reindex(common).dropna()); regs = {tf: set(d.target) & bgn for tf, d in reg.groupby('source')}; regs = {k: v for k, v in regs.items() if len(v) >= 15}
for j, c in enumerate(sorted(big, key=lambda c: -int((cl == c).sum())), 1):
    genes = cl.index[cl == c]; sym = set(names.reindex(genes).dropna()); est = {'nas': [], 'fib': []}
    for acc in ec.COHORTS:
        md = MD[acc]; sc = ((RES[acc].loc[genes].T - RES[acc].loc[genes].mean(1)) / RES[acc].loc[genes].std(1)).mean(1); sc = (sc - sc.mean()) / sc.std(); X = np.column_stack([DES[acc], md.fib.values, md.nas.values]); XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ X.T @ sc.values; s2 = ((sc.values - X @ b) ** 2).sum() / (len(md) - np.linalg.matrix_rank(X))   # same covariates on both sides: the module score comes from residuals, so stage and NAS are fitted with the covariates in the model
        est['fib'].append((b[-2], np.sqrt(s2 * XtXi[-2, -2]))); est['nas'].append((b[-1], np.sqrt(s2 * XtXi[-1, -1])))
    bn, sn, pn = ec.dl_scalar(*zip(*est['nas'])); bf, sf, pf = ec.dl_scalar(*zip(*est['fib'])); idx = (cl == c).values; hub = pd.Series(Rm[np.ix_(idx, idx)].mean(1), index=names.reindex(genes).values).sort_values(ascending=False)
    hm = sorted([(s, len(sym & gs), stats.fisher_exact([[len(sym & gs), len(sym) - len(sym & gs)], [len(gs & bgn) - len(sym & gs), len(bgn) - len(sym) - len(gs & bgn) + len(sym & gs)]], alternative='greater')[1]) for s, gs in SETS.items() if len(sym & gs) >= 3], key=lambda x: x[2])[:3]
    tf = sorted([(k, len(sym & v), stats.fisher_exact([[len(sym & v), len(sym) - len(sym & v)], [len(v) - len(sym & v), len(bgn) - len(sym) - len(v) + len(sym & v)]], alternative='greater')[1]) for k, v in regs.items() if len(sym & v) >= 4], key=lambda x: x[2])[:4]
    rows.append({'module': f'N{j}', 'genes': len(genes), 'NAS at equal stage: pooled beta (P; cohorts with the sign)': '%.2f (%.2g; %d/8)' % (bn, pn, sum(np.sign(e[0]) == np.sign(bn) for e in est['nas'])), 'stage at equal NAS: pooled beta (P; cohorts with the sign)': '%.2f (%.2g; %d/8)' % (bf, pf, sum(np.sign(e[0]) == np.sign(bf) for e in est['fib'])),
                 '_pn': pn, '_bn': bn, 'robust activity genes in the module': int(D1.A_nas_robust.reindex(genes).fillna(False).sum()), 'mean t after surgery': round(RM['bariatric surgery, NASH resolved | t'].reindex(list(sym)).mean(), 2), 'Hallmark (genes, P)': '; '.join('%s (%d, %.1e)' % h for h in hm),
                 'regulons (targets, P)': '; '.join('%s (%d, %.1e)' % h for h in tf), 'hub genes': ', '.join(hub.index[:12].astype(str))})
    mg += [{'module': f'N{j}', 'gene_id': g, 'gene_name': names.get(g, g), 'mean correlation within the module': round(float(h_), 3)} for g, h_ in zip(genes, Rm[np.ix_(idx, idx)].mean(1))]
G3 = pd.DataFrame(rows); G3['NAS FDR'] = ec.bh(G3['_pn'].values); G3 = G3.sort_values('_pn'); G3.drop(columns=['_pn', '_bn']).to_csv(f'{OUT}/Table_G3_network_modules.csv', index=False); pd.DataFrame(mg).to_csv(f'{OUT}/Table_G4_network_module_genes.csv', index=False)
print(G3.drop(columns=['_pn', '_bn']).head(12).T.to_string(), flush=True)

# ---------- figure: Hallmark across layers ----------
plt.rcParams.update({'font.size': 7, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 6.5, 'pdf.fonttype': 42})
keep = NES.index[(FDR < 0.05).sum(1) >= 2]; M = NES.loc[keep].sort_values('RNA, activity (NAS adj.)'); Fd = FDR.loc[M.index]; fig, ax = plt.subplots(figsize=(4.6, 0.19 * len(M) + 1.6)); im = ax.imshow(M.values, cmap='RdBu_r', vmin=-3, vmax=3, aspect='auto')
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        if Fd.values[i, j] < 0.05: ax.text(j, i, '•', ha='center', va='center', fontsize=6, color='black')
ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, rotation=40, ha='right'); ax.set_yticks(range(M.shape[0])); ax.set_yticklabels([s.replace('_', ' ').capitalize() for s in M.index]); cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03); cb.set_label('Normalised enrichment score')
# Methods: Fig_pathways_across_layers.png
# 1. One statistic per gene in each layer: RNA meta-analysis z (activity and composition axes of the primary model), liver protein t (two cohorts), promoter H3K27ac t, and paired change after surgery or diet in GSE83452.
# 2. Pre-ranked enrichment of the 50 Hallmark sets in each layer, with 1,000 random gene sets of the same size as null.
# 3. Sets with FDR < 0.05 in at least two layers are shown, ordered by the score on the RNA activity axis; dots mark FDR < 0.05 within the layer.
fig.savefig(f'{OUT}/Fig_pathways_across_layers.png', dpi=400, bbox_inches='tight'); plt.close(fig); print('DONE')
