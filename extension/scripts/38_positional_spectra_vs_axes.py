"""38 — Positional spectra of the main pipeline against composition and the activity programmes.

Part A (three cohorts of the repository, patients with scores): whitened positional spectra per sample (scripts/common.spectra);
    number of frequencies and band power associated with fibrosis stage, with and without the scores C, H, I, G as covariates,
    and association of each score with the spectrum.
Part B (gene profiles on the positional grid): positional autocorrelation and band power, against permutation of positions, of
    the per-gene effects of the two-axis meta-analysis and of the module memberships.
Part C: is the long-range positional structure of the composition-adjusted fibrosis effect technical? The fibrosis effect is
    re-estimated (OLS, 8 cohorts, DerSimonian-Laird) under models that add the long-gene index, the surgery score (sample type),
    both, or that drop cirrhosis (F4), and the positional structure of each profile is measured again. The same is done for the
    gene-level covariates themselves (log gene length) and for each profile after removing its linear dependence on gene length.

Usage: python 38_positional_spectra_vs_axes.py <repo_root> <geo_dir> <geo_series.pkl> <Table_D1.csv> <activity_modules.pkl>
              <Table_Y4_scores.csv> <Table_S1_surgery_score_per_sample.csv> <outdir> [n_permutations=200]
Output: Table_SP1 ... Table_SP6
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import pyannotables as pa
import ext_common as ec
from common import spectra, load_grid, chrom_lengths, design, ols_t, acf_by_chr, CHR, BANDS, inter, COHORTS as REPO_COHORTS

D1F, MODF, Y4F, SURG, OUT = sys.argv[4:9]; NPERM = int(sys.argv[9]) if len(sys.argv) > 9 else 200; os.makedirs(OUT, exist_ok=True)
X, keep = pd.read_pickle(inter('expr.pkl')); A = pd.read_pickle(inter('expr_adj.pkl')); M = pd.read_pickle(inter('meta.pkl')); grid = load_grid(); N = chrom_lengths(grid)
D1 = pd.read_csv(D1F, index_col=0); MOD = pickle.load(open(MODF, 'rb'))['MOD']; rng = np.random.default_rng(5); g = keep.gene_id.values
LAGS = (1, 2, 5, 10, 20, 50)

# ---------- Part A ----------
Zg = pd.concat([((A[M.index[M.cohorte == c]].T - A[M.index[M.cohorte == c]].mean(axis=1)) / A[M.index[M.cohorte == c]].std(axis=1).replace(0, 1)).T for c in REPO_COHORTS], axis=1)[M.index]
Wl = spectra(A, keep, N); Wz = spectra(Zg, keep, N); per = pd.Series([N[c] / k for c, k in Wl.index], index=Wl.index); band = pd.cut(per, BANDS)
S = pd.read_csv(Y4F, index_col=0); S = S.loc[S.index.intersection(M.index), ['C', 'H', 'I', 'G']]; s = [x for x in M.index[M.estadio != 'Control'] if x in S.index]; print('part A: patients', len(s), flush=True)
MODELS = {'stage only': None, '+ C': ['C'], '+ H': ['H'], '+ I': ['I'], '+ G': ['G'], '+ H, I, G': ['H', 'I', 'G'], '+ C, H, I, G': ['C', 'H', 'I', 'G']}; r1, r2 = [], []
for lab, Wm in [('deviation (z) spectra', Wz), ('log spectra', Wl)]:
    Lw = np.log(Wm); B = Lw.groupby(band.values, observed=True).mean().T
    for mn, ex in MODELS.items():
        D = design(M, s, extra=S[ex] if ex else None); t, df = ols_t(Lw[s].values.T, D); q = multipletests(2 * stats.t.sf(np.abs(t), df), method='fdr_bh')[1]
        r2.append({'spectra': lab, 'term': 'stage', 'model': mn, 'frequencies with FDR < 0.05': int((q < 0.05).sum()), 'of': len(q)}); tb, _ = ols_t(B.loc[s].values, D); r1.append({'spectra': lab, 'term': 'stage', 'model': mn, **{str(b): round(v, 2) for b, v in zip(B.columns, tb)}})
    D = design(M, s, extra=S[['C', 'H', 'I', 'G']])
    for k in 'CHIG':
        t, df = ols_t(Lw[s].values.T, D, col=k); q = multipletests(2 * stats.t.sf(np.abs(t), df), method='fdr_bh')[1]; r2.append({'spectra': lab, 'term': k, 'model': '+ C, H, I, G', 'frequencies with FDR < 0.05': int((q < 0.05).sum()), 'of': len(q)})
        tb, _ = ols_t(B.loc[s].values, D, col=k); r1.append({'spectra': lab, 'term': k, 'model': '+ C, H, I, G', **{str(b): round(v, 2) for b, v in zip(B.columns, tb)}})
pd.DataFrame(r1).to_csv(f'{OUT}/Table_SP1_stage_and_score_effects_per_band.csv', index=False); T2 = pd.DataFrame(r2); T2.to_csv(f'{OUT}/Table_SP2_frequencies_associated_with_stage_and_scores.csv', index=False); print(T2.to_string(index=False), flush=True)


# ---------- positional structure of gene profiles ----------
def structure(prof):
    """Band power (z against permutation of positions) and autocorrelation at LAGS (value and z) for every column of prof (index = grid genes)."""
    bs = lambda Wp: np.log(Wp).groupby(band.values, observed=True).mean()
    obs = bs(spectra(prof, keep, N)); nl = np.array([bs(spectra(prof, keep, N, rng=rng)).values for _ in range(NPERM)])
    Zb = pd.DataFrame((obs.values - nl.mean(0)) / nl.std(0), index=[str(b) for b in obs.index], columns=prof.columns).T.round(1)
    order = {c: keep[keep.chr == c].sort_values('grid_index').gene_id.values for c in CHR}; rows = []
    for col in prof.columns:
        o = acf_by_chr([prof.loc[order[c], col].values for c in CHR], lags=LAGS); na = np.array([acf_by_chr([rng.permutation(prof.loc[order[c], col].values) for c in CHR], lags=LAGS) for _ in range(NPERM)])
        rows.append({'profile': col, **{f'lag {l}': '%.3f (z %.1f)' % (o[j], (o[j] - na[:, j].mean()) / na[:, j].std()) for j, l in enumerate(LAGS)}})
    return Zb, pd.DataFrame(rows)


# ---------- Part B ----------
prof = pd.DataFrame(index=g)
prof['fibrosis effect, unadjusted (composition)'] = D1.U_fib_z.reindex(g).fillna(0).values; prof['fibrosis effect, composition-adjusted'] = D1.A_fib_z.reindex(g).fillna(0).values
prof['NAS effect, composition-adjusted (activity)'] = D1.A_nas_z.reindex(g).fillna(0).values; prof['NAS effect, unadjusted'] = D1.U_nas_z.reindex(g).fillna(0).values
for i, nm in {1: 'M1 (mostly down, smaller)', 2: 'M2 (mostly up, larger)', 3: 'M3 (mostly up, smaller)', 4: 'M4 (mostly down, larger; long genes)'}.items(): prof[nm + ' (membership)'] = np.isin(g, MOD[i]).astype(float)
Zb, AC = structure(prof); Zb.to_csv(f'{OUT}/Table_SP3_axis_profiles_band_power_z_vs_permutation.csv'); AC.to_csv(f'{OUT}/Table_SP4_axis_profiles_positional_autocorrelation.csv', index=False)
pd.set_option('display.width', 280, 'display.max_colwidth', 60); print(Zb.to_string()); print(AC.to_string(index=False), flush=True)

# ---------- Part C ----------
T = pa.tables()['homo_sapiens-GRCh38-ensembl100']; T = T[~T.index.duplicated()]; GLEN = (T['End'] - T['Start']).astype(float); surg = pd.read_csv(SURG).drop_duplicates('sample').set_index('sample').surgery_score
VAR = {'base: markers + IEG + NAS': ([], None), '+ long-gene index': (['lgi'], None), '+ surgery score': (['surg'], None), '+ long-gene index + surgery score': (['lgi', 'surg'], None), 'without cirrhosis (F0-F3 and controls)': ([], 4), 'without cirrhosis, + long-gene index + surgery score': (['lgi', 'surg'], 4)}
PER = {v: {} for v in VAR}
for acc in ec.COHORTS:
    L, Z, md, cov = ec.design_covariates(acc); gl = GLEN.reindex(Z.index).dropna(); md['lgi'] = ec.zc(Z.loc[gl.index[gl >= gl.quantile(.9)]].mean() - Z.loc[gl.index[gl <= gl.quantile(.1)]].mean()); md['surg'] = surg.reindex(md.index).values
    for v, (extra, fmax) in VAR.items():
        k = md.index if fmax is None else md.index[md.fib <= fmax]; e = [x for x in extra if md.loc[k, x].notna().all()]
        if len(k) < 25 or md.loc[k, 'fib'].nunique() < 3 or len(e) < len(extra): continue
        cv = [c for c in cov if md.loc[k, c].nunique() == 2]; o = ec.ols_genes(L[k], md.loc[k], cv + list(ec.MARKERS) + e + ['ieg', 'fib', 'nas'], ['fib']); PER[v][acc] = pd.DataFrame({'x_lfc': o['fib'][0], 'x_se': o['fib'][1]})
profC = pd.DataFrame(index=g); info = []
for v in VAR:
    r = ec.dl_meta(PER[v], 'x', list(PER[v]), min_k=min(5, len(PER[v]))); profC['fibrosis effect | ' + v] = r.z.reindex(g).fillna(0).values; info.append({'model': v, 'cohorts': len(PER[v]), 'genes with FDR < 0.05': int((r.q < 0.05).sum()), 'robust': int(r.robust.sum())})
lg = np.log10(GLEN.reindex(g)); lg = lg.fillna(lg.median()); profC['log10 gene length (gene-level covariate)'] = lg.values
for v in list(VAR)[:1] + list(VAR)[3:4]:
    y = profC['fibrosis effect | ' + v].values; b = np.polyfit(lg.values, y, 1); profC['fibrosis effect | ' + v + ' | residual on gene length'] = y - np.polyval(b, lg.values)
    info.append({'model': v + ': correlation of the per-gene effect with log gene length', 'cohorts': '', 'genes with FDR < 0.05': '', 'robust': '', 'rho': round(stats.spearmanr(lg.values, y)[0], 3)})
ZbC, ACC = structure(profC); ZbC.to_csv(f'{OUT}/Table_SP5_fibrosis_effect_models_band_power_z.csv'); ACC.to_csv(f'{OUT}/Table_SP6_fibrosis_effect_models_positional_autocorrelation.csv', index=False); pd.DataFrame(info).to_csv(f'{OUT}/Table_SP5b_models_summary.csv', index=False)
print(pd.DataFrame(info).fillna('').to_string(index=False)); print(ZbC.iloc[:, -3:].to_string()); print(ACC.to_string(index=False)); print('DONE')
