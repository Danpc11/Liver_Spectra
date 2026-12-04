"""57 — Stage-resolved trajectories: how composition, inflammation and activity programmes change from F0 to F4.

The earlier steps ask whether an effect passes a threshold over the whole range of stages. This step shows the shape of the change
and keeps every estimate with its interval, significant or not. Patients with NAFLD only (controls without NAFLD are left out).
Scores per patient, standardised within cohort: the six cell-type marker scores, the immediate-early score, Hallmark sets
(inflammatory response, TNFA signalling via NFKB, interferon gamma response, epithelial-mesenchymal transition, fatty acid
metabolism, cholesterol homeostasis; marker and IEG genes removed from the sets) and the activity score (robust activity genes of
the primary model, signed).
    (1) per stage: mean difference from F0 in each cohort (stages with 3 patients or more), pooled with a random-effects model;
    (2) slope per stage in the early segment (F0 to F2) and in the late segment (F2 to F4), per cohort (segments with 20 patients
        or more and the three stages present... two or more), pooled; with and without NAS in the model;
    (3) the same slopes for NAS itself;
    (4) change of slope at F2, tested directly: per cohort, score ~ stage + max(stage - 2, 0) over all stages (cohorts with
        patients below and above F2), so the F2 patients enter once; the hinge coefficient is late minus early slope; pooled.
The change of slope is tested for 15 scores; the table gives q over them, and a nominal P with q above 0.05 is exploratory.
The estimates are cross-sectional differences between patients at different stages, not changes within patients. Not every
cohort has every stage: each row states how many cohorts support it, the late segment says how many of its cohorts reach F4,
and the differences from F0 are also given for the cohorts that have all five stages (same cohorts along the curve).
The activity score is built from genes selected for their relation with NAS in these cohorts; its trajectory by stage is
descriptive.

Usage: python 57_stage_resolved_trajectories.py <repo_root> <geo_dir> <geo_series.pkl> <primary Table_D1> <hallmark.gmt> <outdir>
Output: Table_ST1_difference_from_F0_by_stage.csv, Table_ST2_slopes_early_and_late.csv, Table_ST3_per_cohort.csv, Table_ST4_change_of_slope_at_F2.csv, Fig_stage_trajectories.png
"""
import os, sys, warnings
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
from ext_common import COHORTS, MARKERS, IEG, NAMES, design_covariates, dl_scalar
warnings.filterwarnings('ignore')
G = pd.read_csv(sys.argv[4], index_col=0); GMT = sys.argv[5]; OUT = sys.argv[6]; os.makedirs(OUT, exist_ok=True)
HS = {l.split('\t')[0]: set(l.rstrip('\n').split('\t')[2:]) for l in open(GMT)}
SETS = {'Inflammatory response': 'HALLMARK_INFLAMMATORY_RESPONSE', 'TNFA signalling via NFKB': 'HALLMARK_TNFA_SIGNALING_VIA_NFKB', 'Interferon gamma response': 'HALLMARK_INTERFERON_GAMMA_RESPONSE', 'Epithelial-mesenchymal transition': 'HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION',
        'Fatty acid metabolism': 'HALLMARK_FATTY_ACID_METABOLISM', 'Cholesterol homeostasis': 'HALLMARK_CHOLESTEROL_HOMEOSTASIS'}
act = G.index[G.A_nas_robust.astype(bool)]; up, dn = act[G.A_nas_z[act] > 0], act[G.A_nas_z[act] < 0]; zc = lambda v: (v - v.mean()) / v.std()
EN = {'Hepatocito': 'Hepatocyte', 'HSC': 'Stellate cell', 'Colangiocito': 'Cholangiocyte', 'Macrofago': 'Macrophage', 'Linfocito': 'Lymphocyte', 'Endotelio': 'Endothelium'}; CT = set(EN.values()) | set(MARKERS)
per, D = [], {}
for acc in COHORTS:
    L, Z, md, cov = design_covariates(acc); names = NAMES.reindex(Z.index).astype(str); mk = np.zeros(len(Z), bool)
    for ct, p in MARKERS.items(): mk |= names.str.match(p).fillna(False).values
    mk |= names.isin(IEG).values; d = pd.DataFrame({EN.get(ct, ct): md[ct].values for ct in MARKERS}); d['Immediate-early genes'] = md['ieg'].values
    for lab, h in SETS.items(): d[lab] = Z[(names.isin(HS[h]) & ~mk).values].mean().values
    d['Activity score'] = (Z.loc[Z.index.intersection(up)].mean() - Z.loc[Z.index.intersection(dn)].mean()).values; d['stage'] = md.fib.values - 1; d['nas'] = md.nas.values.astype(float); d = d[d.stage >= 0].reset_index(drop=True)
    for c in d.columns[:-2]: d[c] = zc(d[c])
    d['NAS (points)'] = d.nas; D[acc] = d
SC = [c for c in D[COHORTS[0]].columns if c not in ('stage', 'nas')]


def ols(y, X):
    b = np.linalg.pinv(X.T @ X) @ X.T @ y; r = y - X @ b; df = len(y) - np.linalg.matrix_rank(X); return b, np.sqrt(np.diag(np.linalg.pinv(X.T @ X)) * (r ** 2).sum() / df)


rows = []; FULL = [acc for acc, d in D.items() if all(d.stage.value_counts().get(s, 0) >= 3 for s in range(5))]; HASF4 = {acc: bool(d.stage.value_counts().get(4, 0) >= 3) for acc, d in D.items()}; print('cohorts with the five stages:', FULL, flush=True)
for acc, d in D.items():
    n_s = d.stage.value_counts(); ok = [s for s in range(5) if n_s.get(s, 0) >= 3]
    for sc in SC:
        if (d.stage < 2).sum() >= 5 and (d.stage > 2).sum() >= 5:
            for adj in ([False, True] if sc != 'NAS (points)' else [False]):
                X = np.column_stack([np.ones(len(d)), d.stage.values, np.maximum(d.stage.values - 2, 0)] + ([d.nas.values] if adj else [])); b, se = ols(d[sc].values, X); rows.append({'cohort': acc, 'score': sc, 'quantity': 'change of slope at F2 (late minus early)' + (', at equal NAS' if adj else ''), 'estimate': b[2], 'se': se[2], 'n': len(d)})
        if 0 in ok:
            for s in ok[1:]:
                a, b = d[sc][d.stage == s], d[sc][d.stage == 0]; rows.append({'cohort': acc, 'score': sc, 'quantity': f'F{s} minus F0', 'estimate': a.mean() - b.mean(), 'se': np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b)), 'n': len(a) + len(b)})
        for seg, lo, hi in [('early, F0 to F2', 0, 2), ('late, F2 to F4', 2, 4)]:
            k = (d.stage >= lo) & (d.stage <= hi)
            if k.sum() < 20 or d.stage[k].nunique() < 2: continue
            for adj in ([False, True] if sc != 'NAS (points)' else [False]):
                X = np.column_stack([np.ones(k.sum()), d.stage[k].values] + ([d.nas[k].values] if adj else [])); b, se = ols(d[sc][k].values, X); rows.append({'cohort': acc, 'score': sc, 'quantity': f'slope per stage, {seg}' + (', at equal NAS' if adj else ''), 'estimate': b[1], 'se': se[1], 'n': int(k.sum())})
ST3 = pd.DataFrame(rows); ST3['cohort has F4'] = ST3.cohort.map(HASF4); ST3.round(4).to_csv(f'{OUT}/Table_ST3_per_cohort.csv', index=False); pooled = []
ST3 = pd.concat([ST3, ST3[ST3.cohort.isin(FULL) & ST3.quantity.str.contains('minus F0')].assign(quantity=lambda x: x.quantity + ', cohorts with the five stages')], ignore_index=True)
for (sc, q), g in ST3.groupby(['score', 'quantity'], sort=False):
    if len(g) < 2: continue
    B, S, P = dl_scalar(g.estimate.values, g.se.values); pooled.append({'score': sc, 'quantity': q, 'pooled estimate': round(B, 3), '95% interval': '%.2f to %.2f' % (B - 1.96 * S, B + 1.96 * S), 'lo': B - 1.96 * S, 'hi': B + 1.96 * S, 'P': float('%.3g' % P), 'cohorts': len(g), 'of them with F4': int(g['cohort has F4'].sum()), 'cohorts with the pooled sign': int((np.sign(g.estimate) == np.sign(B)).sum()), 'patients': int(g.n.sum())})
PO = pd.DataFrame(pooled); unit = lambda s: 'NAS points' if s == 'NAS (points)' else 'SD of the score'; PO.insert(1, 'unit', PO.score.map(unit))
def bh_(p):
    p = np.asarray(p, float); o = np.argsort(p); r = p[o] * len(p) / (np.arange(len(p)) + 1); r = np.minimum.accumulate(r[::-1])[::-1]; q = np.empty(len(p)); q[o] = np.minimum(r, 1); return q


PO['q (Benjamini-Hochberg over the scores of the same quantity)'] = np.nan
for q_, ix in PO.groupby('quantity').groups.items(): PO.loc[ix, 'q (Benjamini-Hochberg over the scores of the same quantity)'] = np.round(bh_(PO.loc[ix, 'P'].values), 4)
PO[PO.quantity.str.contains('change of slope')].drop(columns=['lo', 'hi']).to_csv(f'{OUT}/Table_ST4_change_of_slope_at_F2.csv', index=False); print(PO[PO.quantity.str.contains('change of slope')].drop(columns=['lo', 'hi', 'unit', 'patients']).to_string(index=False), flush=True)
ST1 = PO[PO.quantity.str.contains('minus F')].drop(columns=['lo', 'hi']); ST1.to_csv(f'{OUT}/Table_ST1_difference_from_F0_by_stage.csv', index=False); ST2 = PO[PO.quantity.str.contains('slope')].drop(columns=['lo', 'hi']); ST2.to_csv(f'{OUT}/Table_ST2_slopes_early_and_late.csv', index=False)
pd.set_option('display.width', 250, 'display.max_rows', 200); 

# ---------- figure ----------
# Methods:
# 1. Eight cohorts, patients with NAFLD (controls without NAFLD excluded); scores are means of gene-wise z values, standardised within cohort.
# 2. Differences are cross-sectional (between patients at different stages). Thin grey lines: mean difference from F0 in each cohort, for stages with 3 patients or more.
# 3. Black line and bars: random-effects pooled difference from F0 with its 95 % interval; the number under each point is the number of cohorts behind it.
# 4. Red dashed line: the same pooled difference in the cohorts that have all five stages.
# 5. Text: pooled slope per stage in the early (F0 to F2) and late (F2 onwards) segments, and the change of slope at F2 from a hinge model, each with its P.
plt.rcParams.update({'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 400, 'savefig.bbox': 'tight', 'font.family': 'DejaVu Sans'})
order = ['Hepatocyte', 'Stellate cell', 'Cholangiocyte', 'Macrophage', 'Lymphocyte', 'Endothelium', 'Inflammatory response', 'TNFA signalling via NFKB', 'Interferon gamma response', 'Epithelial-mesenchymal transition', 'Activity score', 'NAS (points)']; assert all(o in SC for o in order)
fig, axs = plt.subplots(4, 3, figsize=(7.2, 9.6)); fig.subplots_adjust(hspace=0.95, wspace=0.5)
for j, (ax, sc) in enumerate(zip(axs.ravel(), order)):
    for acc in COHORTS:
        g = ST3[(ST3.cohort == acc) & (ST3.score == sc) & ST3.quantity.str.contains('minus F') & ~ST3.quantity.str.contains('five')]
        if len(g): ax.plot([0] + [int(q[1]) for q in g.quantity], [0] + list(g.estimate), color='#b8b8b8', lw=0.7, marker='o', ms=1.8, zorder=1)
    p = PO[(PO.score == sc) & PO.quantity.str.contains('minus F') & ~PO.quantity.str.contains('five')]; pf = PO[(PO.score == sc) & PO.quantity.str.contains('five stages')]; ax.plot([0] + [int(q[1]) for q in pf.quantity], [0] + list(pf['pooled estimate']), color='#c0392b', lw=1.1, ls='--', marker='s', ms=2.5, zorder=2); xs = [int(q[1]) for q in p.quantity]; ax.errorbar([0] + xs, [0] + list(p['pooled estimate']), yerr=[[0] + list(p['pooled estimate'] - p.lo), [0] + list(p.hi - p['pooled estimate'])], color='k', lw=1.4, marker='o', ms=3.5, capsize=2, zorder=3)
    y0, y1 = ax.get_ylim(); ax.set_ylim(y0 - 0.14 * (y1 - y0), y1)
    for x_, n_ in zip(xs, p.cohorts): ax.text(x_, y0 - 0.11 * (y1 - y0), str(n_), ha='center', va='bottom', fontsize=6, color='#555555')
    ax.axhline(0, color='k', lw=0.4); ax.set_xticks(range(5)); ax.set_xticklabels([f'F{s}' for s in range(5)]); ax.set_ylabel('Difference from F0\n(%s)' % ('points' if sc == 'NAS (points)' else 'SD')); txt = []
    for seg, lab in [('early, F0 to F2', 'F0-F2'), ('late, F2 to F4', 'F2 on')]:
        r = PO[(PO.score == sc) & (PO.quantity == f'slope per stage, {seg}')]
        if len(r): txt.append('%s: %+.2f per stage, P = %.2g' % (lab, r['pooled estimate'].iloc[0], r.P.iloc[0]))
    r = PO[(PO.score == sc) & (PO.quantity == 'change of slope at F2 (late minus early)')]
    if len(r): txt.append('change at F2: %+.2f, P = %.2g' % (r['pooled estimate'].iloc[0], r.P.iloc[0]))
    ax.set_title(('NAS' if sc == 'NAS (points)' else sc + (' markers' if sc in CT else '')) + '\n' + '\n'.join(txt), loc='left', fontsize=7)
    if j == 0: ax.text(-0.42, 1.6, 'A', transform=ax.transAxes, fontsize=10, fontweight='bold')
    if j == 6: ax.text(-0.42, 1.6, 'B', transform=ax.transAxes, fontsize=10, fontweight='bold')
fig.savefig(f'{OUT}/Fig_stage_trajectories.png'); plt.close(fig); print('DONE')
