"""49 — A second plasma proteome: De Nardo et al. 2025 (bariatric cohort; no pathology, MASL, MASH), against ATLAS.

The plasma proteins that follow NAS at equal stage in ATLAS (step 47) are tested in an independent cohort measured twice:
non-depleted plasma (Supplementary Table 2) and plasma after enrichment (Supplementary Table 6). The cohort gives the histological
group only, so the contrast is the trend no pathology < MASL < MASH (limma-style moderated linear model on the deposited log values).
    (1) per protein: trend across the three groups in each of the two measurements;
    (2) agreement with ATLAS over all shared proteins (rank correlation of the t statistics) and with the activity axis of liver RNA;
    (3) replication of the ATLAS proteins with FDR < 0.05 for NAS: same direction and P in each measurement.

Usage: python 49_plasma_replication_DeNardo.py <uploads_dir with mmc3.xlsx and mmc4.xlsx> <Table_N4_plasma_ATLAS_per_protein.csv> <primary Table_D1> <outdir>
Output: Table_PL1_DeNardo_plasma_per_protein.csv, Table_PL2_agreement.csv, Table_PL3_replication_of_ATLAS_NAS_proteins.csv
"""
import os, sys, glob
import numpy as np, pandas as pd
from scipy import stats, special
import openpyxl

UP, N4, D1, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True); A = pd.read_csv(N4, index_col=0); G = pd.read_csv(D1, index_col=0).drop_duplicates('gene_name').set_index('gene_name')


def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p); q = np.full(p.shape, np.nan); o = np.argsort(p[ok]); r = p[ok][o] * ok.sum() / (np.arange(ok.sum()) + 1); r = np.minimum.accumulate(r[::-1])[::-1]; t = np.empty(ok.sum()); t[o] = np.minimum(r, 1); q[ok] = t; return q


def trigamma_inv(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        d = special.polygamma(1, y) * (1 - special.polygamma(1, y) / x) / special.polygamma(2, y); y += d
        if abs(d / y) < 1e-8: break
    return y


def trend(L, x):
    res = []
    for y in L.values:
        ok = ~np.isnan(y)
        if ok.sum() < 20 or len(set(x[ok])) < 3: res.append((np.nan, np.nan, np.nan, np.nan)); continue
        X = np.column_stack([np.ones(ok.sum()), x[ok]]); XtXi = np.linalg.inv(X.T @ X); b = XtXi @ X.T @ y[ok]; d = ok.sum() - 2; res.append((b[1], XtXi[1, 1], ((y[ok] - X @ b) ** 2).sum() / d, d))
    b, v, s2, df = map(np.array, zip(*res)); ok = np.isfinite(s2) & (s2 > 0); e = np.log(s2[ok]) - special.digamma(df[ok] / 2) + np.log(df[ok] / 2); ev = e.var(ddof=1) - special.polygamma(1, df[ok] / 2).mean()
    d0, s02 = (2 * trigamma_inv(ev), None) if ev > 0 else (1e6, None); s02 = np.exp(e.mean() + special.digamma(d0 / 2) - np.log(d0 / 2)) if ev > 0 else np.exp(e.mean()); sp = (d0 * s02 + df * s2) / (d0 + df); t = b / np.sqrt(sp * v)
    return pd.DataFrame({'beta': b, 't': t, 'P': 2 * stats.t.sf(np.abs(t), d0 + df)}, index=L.index)


def read(pat):
    ws = openpyxl.load_workbook(glob.glob(os.path.join(UP, pat))[0], read_only=True).worksheets[0]; rows = list(ws.iter_rows(values_only=True)); h = next(i for i, r in enumerate(rows) if r and r[0] == 'Histopathology')
    d = pd.DataFrame(rows[h + 1:], columns=rows[h]); d = d[d.Histopathology.notna()]; grp = d.Histopathology.astype(str).str.strip(); L = d.drop(columns='Histopathology').apply(pd.to_numeric, errors='coerce').T; L.index = [str(c).split(';')[0] for c in L.index]; L = L[~L.index.duplicated()]
    return L[(L.notna().mean(1) >= 0.7).values], grp


PL1, rows2 = [], []; code = lambda g: g.str.lower().map(lambda s: 0 if 'no' in s else 2 if 'mash' in s else 1 if 'masl' in s else np.nan)
for pat, lab in [('*mmc3.xlsx', 'non-depleted plasma'), ('*mmc4.xlsx', 'enriched plasma')]:
    L, grp = read(pat); x = code(grp).values.astype(float); keep = ~np.isnan(x); r = trend(L.loc[:, keep], x[keep]); r['FDR'] = bh(r.P.values); r.columns = [f'{lab} | {c}' for c in r.columns]; PL1.append(r)
    print(lab, '| samples', int(keep.sum()), grp[keep].value_counts().to_dict(), '| proteins', len(L), '| FDR < 0.05:', int((r[f'{lab} | FDR'] < 0.05).sum()), flush=True); t = r[f'{lab} | t']
    for nm, ref in [('ATLAS plasma, NAS at equal stage (t)', A['plasma: NAS | t']), ('ATLAS plasma, stage at equal NAS (t)', A['plasma: fibrosis stage | t']), ('liver RNA, activity axis (z)', G.A_nas_z), ('liver RNA, composition axis (z)', G.U_fib_z)]:
        k = t.dropna().index.intersection(ref.dropna().index); rho, p = stats.spearmanr(t[k], ref[k]); rows2.append({'De Nardo measurement': lab, 'trend no pathology < MASL < MASH against': nm, 'shared proteins': len(k), 'Spearman rho': round(rho, 3), 'P': p, 'same sign (%)': round(100 * (np.sign(t[k]) == np.sign(ref[k])).mean(), 1)})
PL1 = pd.concat(PL1, axis=1); PL1['ATLAS plasma: NAS | t'] = A['plasma: NAS | t'].reindex(PL1.index); PL1['ATLAS plasma: NAS | FDR'] = A['plasma: NAS | FDR'].reindex(PL1.index); PL1['liver RNA activity z'] = G.A_nas_z.reindex(PL1.index); PL1.index.name = 'gene_name'; PL1.round(5).to_csv(f'{OUT}/Table_PL1_DeNardo_plasma_per_protein.csv')
PL2 = pd.DataFrame(rows2); PL2.to_csv(f'{OUT}/Table_PL2_agreement.csv', index=False); pd.set_option('display.width', 250, 'display.max_colwidth', 60); print(PL2.to_string(index=False), flush=True)
hit = A.index[A['plasma: NAS | FDR'] < 0.05]; R = pd.DataFrame({'ATLAS t': A.loc[hit, 'plasma: NAS | t'].round(2), 'ATLAS FDR': A.loc[hit, 'plasma: NAS | FDR'].round(4)})
for lab in ['non-depleted plasma', 'enriched plasma']: R[f'{lab} t'] = PL1[f'{lab} | t'].reindex(hit).round(2); R[f'{lab} P'] = PL1[f'{lab} | P'].reindex(hit)
tt = R[['non-depleted plasma t', 'enriched plasma t']]; R['measured in De Nardo'] = tt.notna().any(axis=1); R['same direction in every measurement'] = [bool(np.all(np.sign(r_.dropna()) == np.sign(a_))) if r_.notna().any() else np.nan for a_, (_, r_) in zip(R['ATLAS t'], tt.iterrows())]
R['replicated (same direction, P < 0.05 in at least one)'] = R['same direction in every measurement'].fillna(False).astype(bool) & (R[['non-depleted plasma P', 'enriched plasma P']].min(axis=1) < 0.05); R.index.name = 'protein'; R.sort_values('ATLAS FDR').to_csv(f'{OUT}/Table_PL3_replication_of_ATLAS_NAS_proteins.csv')
print(R.sort_values('ATLAS FDR').to_string()); m = R['measured in De Nardo']; print('ATLAS NAS proteins %d | measured in De Nardo %d | same direction %d | replicated %d' % (len(R), m.sum(), int(R.loc[m, 'same direction in every measurement'].sum()), int(R['replicated (same direction, P < 0.05 in at least one)'].sum()))); print('DONE')
