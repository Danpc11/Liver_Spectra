"""26 — Chromatin support for the two axes and regulon-level summary.

(1) GSE267119: H3K27ac CUT&RUN counts in 99 liver biopsies taken at bariatric surgery (one sampling route), with steatosis,
    ballooning, lobular inflammation and fibrosis. Per peak: log2 CPM ~ sex + fibrosis + NAS, moderated t (limma-style).
    Peaks are assigned to genes (promoter: TSS +/- 1 kb; region: all peaks within 50 kb of the TSS) and compared with the
    transcriptomic axes of step 21.
(2) Regulon activity (DoRothEA A-C, univariate linear model on per-gene statistics) for every version of the activity axis,
    the within-patient longitudinal change, tesamorelin, surgery with dexamethasone, and promoter H3K27ac.

Usage: python 26_chromatin_and_regulons.py <h3k27ac_counts.txt.gz> <meta.pkl> <Table_D1.csv> <Table_S2.csv> <Table_F3.csv> <Table_F1.csv> <Table_H1.csv> <regulons.csv> <outdir>
"""
import os, sys, gzip, warnings, numpy as np, pandas as pd
from scipy import stats, special
warnings.filterwarnings('ignore')
CNT, META, D1F, S2F, F3F, F1F, H1F, REG, OUT = sys.argv[1:10]
os.makedirs(OUT, exist_ok=True)
D1 = pd.read_csv(D1F, index_col=0); S2 = pd.read_csv(S2F, index_col=0); F3 = pd.read_csv(F3F, index_col=0); F1 = pd.read_csv(F1F, index_col=0); H1 = pd.read_csv(H1F, index_col=0)


def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p); q = np.full(p.shape, np.nan); o = np.argsort(p[ok]); r = p[ok][o] * ok.sum() / (np.arange(ok.sum()) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; t = np.empty(ok.sum()); t[o] = np.minimum(r, 1); q[ok] = t; return q


def trigamma_inv(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y); d = tri * (1 - tri / x) / special.polygamma(2, y); y = y + d
        if abs(d / y) < 1e-8: break
    return y


# ---------- (1) H3K27ac ----------
with gzip.open(CNT, 'rt') as f: cols = [c.strip('"') for c in f.readline().split()]
X = pd.read_csv(CNT, sep=' ', skiprows=1, header=None, index_col=0); X.columns = cols; X.index = X.index.str.strip('"')
m = pd.read_pickle(META).reindex(cols); nas = m[['steatosis', 'balloning', 'lobular inflammation']].astype(float).sum(axis=1); fib = m['fibrosis nas_tidy'].astype(float); sex = (m.Sex == 'M').astype(float)
print('H3K27ac peaks', X.shape, '| NAS', nas.value_counts().sort_index().to_dict(), '| fibrosis', fib.value_counts().sort_index().to_dict(), '| corr(NAS, fibrosis) %.2f' % np.corrcoef(nas, fib)[0, 1], flush=True)
X = X[(X >= 10).mean(axis=1) >= 0.5]; lg = np.log(X.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); L = np.log2(X / sf + 1)
Dm = np.column_stack([np.ones(len(cols)), sex, fib, nas]); XtXi = np.linalg.inv(Dm.T @ Dm); B = XtXi @ Dm.T @ L.values.T; res = L.values.T - Dm @ B; df = len(cols) - 4; s2 = (res ** 2).sum(0) / df
e = np.log(s2) - special.digamma(df / 2) + np.log(df / 2); em = e.mean(); ev = ((e - em) ** 2).sum() / (len(e) - 1) - special.polygamma(1, df / 2)
d0 = 2 * trigamma_inv(ev) if ev > 0 else np.inf; s02 = np.exp(em + special.digamma(d0 / 2) - np.log(d0 / 2)) if np.isfinite(d0) else np.exp(em)
sp = (d0 * s02 + df * s2) / (d0 + df) if np.isfinite(d0) else np.full_like(s2, s02); dft = d0 + df if np.isfinite(d0) else 1e6
PK = pd.DataFrame(index=L.index); PK['mean_log2'] = L.mean(axis=1).values
for j, nm in [(2, 'fib'), (3, 'nas')]:
    t = B[j] / np.sqrt(sp * XtXi[j, j]); p = 2 * stats.t.sf(np.abs(t), dft); PK[nm + '_beta'] = B[j]; PK[nm + '_t'] = t; PK[nm + '_p'] = p; PK[nm + '_q'] = bh(p)
c = PK.index.str.extract(r'^(chr[^:]+):(\d+)-(\d+)$'); PK['chr'] = c[0].values; PK['start'] = c[1].astype(int).values; PK['end'] = c[2].astype(int).values
print('peaks tested', len(PK), '| prior df %.1f' % d0, '| NAS: FDR<0.05 gained', int(((PK.nas_q < 0.05) & (PK.nas_t > 0)).sum()), 'lost', int(((PK.nas_q < 0.05) & (PK.nas_t < 0)).sum()),
      '| fibrosis: gained', int(((PK.fib_q < 0.05) & (PK.fib_t > 0)).sum()), 'lost', int(((PK.fib_q < 0.05) & (PK.fib_t < 0)).sum()), flush=True)

import pyannotables as pa
TAB = pa.tables()


def assign(build):
    g = TAB[f'homo_sapiens-{build}-ensembl100']; g = pd.DataFrame({'gene_id': g.index, 'chr': 'chr' + g.Chromosome.astype(str).values, 'start': g.Start.values, 'end': g.End.values, 'strand': g.Strand.astype(str).values}).drop_duplicates('gene_id')
    plus = g.strand.astype(str).isin(['1', '+', '1.0']); g['tss'] = np.where(plus, g.start, g.end); g = g[g.gene_id.isin(D1.index)]
    prom, reg = {}, {}
    for ch, pk in PK.groupby('chr'):
        gg = g[g.chr == ch]
        if not len(gg): continue
        ps, pe, pi = pk.start.values, pk.end.values, pk.index.values
        for gid, tss in zip(gg.gene_id.values, gg.tss.values):
            a = (ps <= tss + 1000) & (pe >= tss - 1000); b = (ps <= tss + 50000) & (pe >= tss - 50000)
            if a.any(): prom[gid] = pi[a]
            if b.any(): reg[gid] = pi[b]
    return prom, reg


best = None
for build in ['GRCh38', 'GRCh37']:
    pr_, rg_ = assign(build); print('build', build, '| genes with a peak at the TSS +/- 1 kb:', len(pr_), flush=True)
    if best is None or len(pr_) > len(best[1]): best = (build, pr_, rg_)
BUILD, prom, reg = best; print('genome build used for the peaks:', BUILD, flush=True); open(f'{OUT}/h3k27ac_build.txt', 'w').write(BUILD)
GT = pd.DataFrame(index=D1.index); GT['gene_name'] = D1.gene_name
for nm in ['nas', 'fib']:
    GT[f'promoter_{nm}_t'] = pd.Series({k: PK.loc[v, nm + '_t'].mean() for k, v in prom.items()}); GT[f'region_{nm}_t'] = pd.Series({k: PK.loc[v, nm + '_t'].mean() for k, v in reg.items()})
GT['promoter_peaks'] = pd.Series({k: len(v) for k, v in prom.items()}); GT['region_peaks'] = pd.Series({k: len(v) for k, v in reg.items()})
for c_ in ['A_nas_z', 'A_fib_z', 'U_nas_z', 'U_fib_z', 'A_nas_robust', 'U_fib_robust', 'A_fib_robust']: GT[c_] = D1[c_]
print('genes with a promoter peak', int(GT.promoter_nas_t.notna().sum()), 'of', len(GT), '(a low share would indicate another genome build)', flush=True)
GT.round(4).to_csv(f'{OUT}/Table_C2_H3K27ac_per_gene.csv'); PK.round(5).to_csv(f'{OUT}/Table_C1_H3K27ac_per_peak.csv'); PK.to_pickle(f'{OUT}/h3k27ac_peaks.pkl')
rows = []
for scope in ['promoter', 'region']:
    for ax, axn in [('nas', 'activity'), ('fib', 'fibrosis')]:
        t = GT[f'{scope}_{ax}_t']
        for ref in ['A_nas_z', 'U_nas_z', 'A_fib_z', 'U_fib_z']:
            ok = t.notna() & GT[ref].notna(); r = stats.spearmanr(t[ok], GT.loc[ok, ref]); rows.append({'H3K27ac': f'{scope}, {axn} (t for {ax.upper() if ax == "nas" else "fibrosis"})', 'compared with': ref, 'genes': int(ok.sum()), 'Spearman rho': round(r[0], 3), 'P': r[1]})
C3 = pd.DataFrame(rows); C3.to_csv(f'{OUT}/Table_C3_H3K27ac_vs_axes_correlation.csv', index=False); pd.set_option('display.width', 250, 'display.max_columns', 30, 'display.max_rows', 200); print(C3.to_string(index=False), flush=True)
rows = []
SETS = {'activity up (robust)': D1.A_nas_robust.astype(bool) & (D1.A_nas_z > 0), 'activity down (robust)': D1.A_nas_robust.astype(bool) & (D1.A_nas_z < 0),
        'fibrosis up, unadjusted (robust)': D1.U_fib_robust.astype(bool) & (D1.U_fib_z > 0), 'fibrosis down, unadjusted (robust)': D1.U_fib_robust.astype(bool) & (D1.U_fib_z < 0)}
for scope in ['promoter', 'region']:
    for ax in ['nas', 'fib']:
        t = GT[f'{scope}_{ax}_t'].dropna()
        for nm, sel in SETS.items():
            a = t[t.index.isin(sel.index[sel])]; b = t[~t.index.isin(sel.index[sel])]; u = stats.mannwhitneyu(a, b)
            rows.append({'H3K27ac': f'{scope}, t for {"NAS" if ax == "nas" else "fibrosis"}', 'gene set': nm, 'genes': len(a), 'median t': round(float(a.median()), 2), 'median t, other genes': round(float(b.median()), 2), 'share t>0': round(float((a > 0).mean()), 3),
                         'share t>0, other genes': round(float((b > 0).mean()), 3), 'Mann-Whitney P': u.pvalue})
C4 = pd.DataFrame(rows); C4.to_csv(f'{OUT}/Table_C4_H3K27ac_at_axis_genes.csv', index=False); print(C4.to_string(index=False), flush=True)

# ---------- (2) regulons ----------
R = pd.read_csv(REG); SIGS = {'activity: marker-adjusted (primary)': D1.A_nas_z, 'activity: reference fractions': S2.R_nas_z, 'activity: patients only': S2.Ap_nas_z, 'activity: + surgery score': S2.S_nas_z,
                              'longitudinal dNAS (within patient)': F3.dNAS_z, 'promoter H3K27ac vs NAS': GT.promoter_nas_t, 'tesamorelin vs placebo': F1.z_comp_adj, 'surgery + dexamethasone': H1.surgery_DEX_stat,
                              'fibrosis: unadjusted': D1.U_fib_z, 'fibrosis: marker-adjusted': D1.A_fib_z, 'promoter H3K27ac vs fibrosis': GT.promoter_fib_t}
name2id = pd.Series(D1.index, index=D1.gene_name); name2id = name2id[~name2id.index.duplicated()]; R['gid'] = name2id.reindex(R.target).values; R = R.dropna(subset=['gid'])
TF = {}
for nm, s in SIGS.items():
    s = s.dropna(); s = s[~s.index.duplicated()]; out = {}
    for tf, d in R.groupby('tf'):
        d = d[d.gid.isin(s.index)].drop_duplicates('gid')
        if len(d) < 10: continue
        x = pd.Series(0.0, index=s.index); x[d.gid.values] = d.mor.values; r = np.corrcoef(x.values, s.values)[0, 1]; out[tf] = r * np.sqrt((len(s) - 2) / (1 - r ** 2))
    TF[nm] = pd.Series(out)
TF = pd.DataFrame(TF); TF['n_targets'] = R[R.gid.isin(D1.index)].groupby('tf').gid.nunique()
act = ['activity: marker-adjusted (primary)', 'activity: reference fractions', 'activity: patients only', 'activity: + surgery score']
p = 2 * stats.norm.sf(TF[act[0]].abs()); TF['primary_q'] = bh(p)
TF['same sign, 4 activity models'] = (np.sign(TF[act]).abs().sum(axis=1) == 4) & (np.sign(TF[act]).nunique(axis=1) == 1); TF['min |t|, 4 activity models'] = TF[act].abs().min(axis=1)
TF['same sign longitudinal'] = np.sign(TF['longitudinal dNAS (within patient)']) == np.sign(TF[act[0]]); TF['same sign H3K27ac'] = np.sign(TF['promoter H3K27ac vs NAS']) == np.sign(TF[act[0]])
TF['consistent'] = TF['same sign, 4 activity models'] & (TF['min |t|, 4 activity models'] > 2) & TF['same sign longitudinal'] & TF['same sign H3K27ac'] & (TF.primary_q < 0.05)
TF = TF.sort_values(act[0], ascending=False); TF.round(3).to_csv(f'{OUT}/Table_C5_regulon_activity_all_signatures.csv')
show = act + ['longitudinal dNAS (within patient)', 'promoter H3K27ac vs NAS', 'tesamorelin vs placebo', 'surgery + dexamethasone', 'fibrosis: unadjusted', 'n_targets', 'primary_q']
T2 = TF[show].copy(); T2.columns = ['A', 'R', 'Ap', 'S', 'longit', 'H3K27ac', 'tesa', 'surgDEX', 'fibU', 'n', 'q']
print('consistent regulons:', int(TF.consistent.sum())); print(T2[TF.consistent].round(2).to_string(), flush=True)
print('selected metabolic regulons'); print(T2.reindex(['SREBF1', 'SREBF2', 'PPARA', 'PPARG', 'NR1H3', 'HNF4A', 'HNF1A', 'FOXO1', 'FOXA1', 'FOXA2', 'CEBPA', 'CEBPB', 'NR3C1', 'STAT5A', 'STAT5B', 'STAT3', 'CREB1', 'ESRRA', 'XBP1', 'ATF4', 'ATF6', 'NFE2L2', 'TEAD1', 'E2F4', 'MYC', 'TP53', 'ESR1', 'AR']).round(2).to_string(), flush=True)
print('DONE', flush=True)
