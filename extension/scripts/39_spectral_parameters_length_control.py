"""39 — Control of the spectral results of the main pipeline for the long-gene axis and for composition.

The long-gene index (LGI: mean z of the top decile of gene length minus the bottom decile, per sample) is a technical axis and gene
length is organised along the genome (step 38). This step repeats the stage models of steps 02 and 03 of the main pipeline with LGI
and with the composition score C as covariates, in the three cohorts of the repository:
    (1) stage effect on band power of the log and deviation spectra, and number of stage-associated frequencies (step 02);
    (2) stage effect on the spectral parameters: offset, exponent, number of peaks, residual sd (step 03, Table S3c);
    (3) stage effect on the aperiodic exponent of each chromosome (step 03, Table S3d).
All models are fitted on the same patients (those with scores), with design = cohort + sex + ordinal stage (common.design).

Usage: python 39_spectral_parameters_length_control.py <repo_root> <Table_Y4_scores.csv> <outdir>
Output: Table_SQ1 ... Table_SQ4
"""
import os, sys
ROOT, Y4F, OUT = sys.argv[1:4]; sys.path.insert(0, os.path.join(ROOT, 'scripts')); os.makedirs(OUT, exist_ok=True)
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import pyannotables as pa
from common import spectra, load_grid, chrom_lengths, design, ols_t, tab, inter, CHR, BANDS, COHORTS

X, keep = pd.read_pickle(inter('expr.pkl')); A = pd.read_pickle(inter('expr_adj.pkl')); M = pd.read_pickle(inter('meta.pkl')); grid = load_grid(); N = chrom_lengths(grid)
Zg = pd.concat([((A[M.index[M.cohorte == c]].T - A[M.index[M.cohorte == c]].mean(axis=1)) / A[M.index[M.cohorte == c]].std(axis=1).replace(0, 1)).T for c in COHORTS], axis=1)[M.index]
T = pa.tables()['homo_sapiens-GRCh38-ensembl100']; T = T[~T.index.duplicated()]; gl = (T['End'] - T['Start']).astype(float).reindex(Zg.index).dropna()
lgi = Zg.loc[gl.index[gl >= gl.quantile(.9)]].mean() - Zg.loc[gl.index[gl <= gl.quantile(.1)]].mean()
S = pd.read_csv(Y4F, index_col=0); S = S.loc[S.index.intersection(M.index), ['C', 'H', 'I', 'G']].copy(); S['LGI'] = lgi.reindex(S.index)
S['LGI'] = S.groupby(M.cohorte.reindex(S.index)).LGI.transform(lambda v: (v - v.mean()) / v.std())
s = [x for x in M.index[M.estadio != 'Control'] if x in S.index]; print('patients', len(s), '| rho(LGI, G) %.2f | rho(LGI, C) %.2f | rho(LGI, stage) %.2f' % (stats.spearmanr(S.LGI[s], S.G[s])[0], stats.spearmanr(S.LGI[s], S.C[s])[0], stats.spearmanr(S.LGI[s], M.orden[s])[0]), flush=True)
MODELS = {'stage only': None, '+ LGI': ['LGI'], '+ C': ['C'], '+ LGI + C': ['LGI', 'C']}

# ---------- (1) spectra ----------
Wl = spectra(A, keep, N); Wz = spectra(Zg, keep, N); per = pd.Series([N[c] / k for c, k in Wl.index], index=Wl.index); band = pd.cut(per, BANDS); r1, r2 = [], []
for lab, Wm in [('log spectra', Wl), ('deviation (z) spectra', Wz)]:
    Lw = np.log(Wm); B = Lw.groupby(band.values, observed=True).mean().T
    for mn, ex in MODELS.items():
        D = design(M, s, extra=S[ex] if ex else None); t, df = ols_t(Lw[s].values.T, D); q = multipletests(2 * stats.t.sf(np.abs(t), df), method='fdr_bh')[1]
        r2.append({'spectra': lab, 'model': mn, 'frequencies with stage effect, FDR < 0.05': int((q < 0.05).sum()), 'of': len(q)}); tb, _ = ols_t(B.loc[s].values, D); r1.append({'spectra': lab, 'term': 'stage', 'model': mn, **{str(b): round(v, 2) for b, v in zip(B.columns, tb)}})
    D = design(M, s, extra=S[['LGI', 'C']])
    for k in ['LGI', 'C']:
        tb, _ = ols_t(B.loc[s].values, D, col=k); r1.append({'spectra': lab, 'term': k, 'model': '+ LGI + C', **{str(b): round(v, 2) for b, v in zip(B.columns, tb)}})
SQ1 = pd.DataFrame(r1); SQ1.to_csv(f'{OUT}/Table_SQ1_stage_effect_per_band_with_length_control.csv', index=False); SQ2 = pd.DataFrame(r2); SQ2.to_csv(f'{OUT}/Table_SQ2_stage_associated_frequencies_with_length_control.csv', index=False)
pd.set_option('display.width', 280, 'display.max_colwidth', 50); print(SQ2.to_string(index=False)); print(SQ1.to_string(index=False), flush=True)

# ---------- (2) spectral parameters, (3) exponent per chromosome ----------
SP = pd.read_csv(tab('Table_S3a_specparam_per_sample_chromosome.csv')); SP['chr'] = SP.chr.astype(str); rows = []
for var in ['offset', 'exponent', 'n_peaks', 'sd_resid']:
    y = SP.groupby('sample')[var].mean().loc[s].values[:, None]; r_ = {'parameter': var}
    for mn, ex in MODELS.items():
        D = design(M, s, extra=S[ex] if ex else None); t, df = ols_t(y, D); r_[mn] = '%.2f (P %.2g)' % (t[0], 2 * stats.t.sf(abs(t[0]), df))
    D = design(M, s, extra=S[['LGI', 'C']])
    for k in ['LGI', 'C']: t, df = ols_t(y, D, col=k); r_['effect of ' + k] = '%.2f (P %.2g)' % (t[0], 2 * stats.t.sf(abs(t[0]), df))
    rows.append(r_)
SQ3 = pd.DataFrame(rows); SQ3.to_csv(f'{OUT}/Table_SQ3_spectral_parameters_vs_stage_with_length_control.csv', index=False); print(SQ3.to_string(index=False), flush=True)
E = SP.pivot(index='sample', columns='chr', values='exponent').loc[s, CHR]; out = pd.DataFrame({'chr': CHR})
for mn, ex in MODELS.items():
    D = design(M, s, extra=S[ex] if ex else None); t, df = ols_t(E.values, D); p = 2 * stats.t.sf(np.abs(t), df); out['t stage | ' + mn] = np.round(t, 2); out['q | ' + mn] = multipletests(p, method='fdr_bh')[1]
D = design(M, s, extra=S[['LGI', 'C']])
for k in ['LGI', 'C']: t, df = ols_t(E.values, D, col=k); out['t ' + k + ' | + LGI + C'] = np.round(t, 2)
gk = keep.assign(len_kb=(T['End'] - T['Start']).reindex(keep.gene_id).values / 1e3); out['median gene length of the chromosome (kb)'] = out.chr.map(gk.groupby('chr').len_kb.median()).round(1)
out.to_csv(f'{OUT}/Table_SQ4_exponent_per_chromosome_with_length_control.csv', index=False)
print(out[[c for c in out.columns if not c.startswith('q')]].to_string(index=False))
print('chromosomes with stage effect on the exponent, FDR < 0.05:', {mn: int((out['q | ' + mn] < 0.05).sum()) for mn in MODELS})
tt = out['t stage | stage only']; print('across chromosomes: rho(t stage, t LGI) %.2f | rho(t stage, t C) %.2f | rho(t stage, median gene length) %.2f' % (stats.spearmanr(tt, out['t LGI | + LGI + C'])[0], stats.spearmanr(tt, out['t C | + LGI + C'])[0], stats.spearmanr(tt, out['median gene length of the chromosome (kb)'])[0]))
print('DONE')
