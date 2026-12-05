"""62 — Biology of the two phases: regulators and cell programmes before and after F2, what is fixed, what reverts, and where
the drugs act.

Patients with NAFLD of the eight RNA cohorts; every score is standardised within cohort.
    Scores   (a) transcription-factor activity: CollecTRI regulons with 10 expressed targets or more, mean of the gene-wise z of the
                 targets weighted by the sign of the interaction;
             (b) curated signatures of hepatocyte metabolism, zonation, resident cells, the fibrotic niche and mechanotransduction
                 (extension/metadata/phase_signatures.csv), mean z of the genes present;
             (c) the principal targets of the curated drugs (step 60), gene by gene.
    Tests    per cohort and pooled with a random-effects model, as in step 57: slope per stage from F0 to F2 (early) and from F2 on
             (late), change of slope at F2 (hinge), difference from F0 at each stage, and the coefficient of NAS at equal stage.
             BH q over the regulons, and over the signatures.
    Segment  where an association with stage is detected: 'early segment' when the early slope has q < 0.05 (P < 0.05 for
             signatures and genes) and the late slope does not; 'late segment' for the reverse; 'both segments' (same sign);
             'opposite signs'; otherwise 'neither'. This label says in which segment a slope is detected. It is not a test that
             the two slopes differ: that test is the change of slope at F2 (hinge), reported with its own P and q, and the
             script prints how many scores pass it.
    Reversal change after bariatric surgery with NASH resolved (GSE83452, step 52), per gene (paired t). For a signature: mean t of
             its genes against 5,000 random gene sets of the same size (two-sided). For a regulon: its activity t in that layer (step 53).
    Layers   for the robust genes of the composition component (stage, not adjusted) and of the activity component (NAS, adjusted):
             share whose promoter methylation (GSE180474, advanced fibrosis) and promoter H3K27ac (GSE267119) have the sign
             expected from the RNA, and share whose change after surgery has the opposite sign to the RNA effect; sign test
             against 50 %. For surgery the table also gives the genes that pass FDR < 0.05 in that direction. Agreement of sign
             that falls after the cell-type scores is compatible with a change of composition; telling it from a change within
             a cell type needs an independent measurement (step 63).
    Drugs    programmes on which the curated drugs act (extension/metadata/programmes_and_drugs.csv), with the statistics above.
The slopes are cross-sectional. The signatures are curated by hand from the single-cell literature of the human liver; the
ductular-reaction and stellate signatures share genes with the composition scores by construction.

Usage: python 62_biology_of_the_two_phases.py <repo_root> <geo_dir> <geo_series.pkl> <primary Table_D1> <CollecTRI_regulons.csv> <phase_signatures.csv>
              <programmes_and_drugs.csv> <Table_T9 of step 60> <Table_RM3 of step 52> <Table_G2 of step 53> <Table_ME3 of step 55> <Table_K3c of step 51> <outdir>
Output: Table_BP1_regulons_by_phase.csv, Table_BP2_signatures_by_phase.csv, Table_BP3_fixed_and_reversible_by_component.csv,
        Table_BP4_drug_targets_by_phase.csv, Table_BP5_programmes_and_drugs.csv, Table_BP6_difference_from_F0.csv, Table_BP7_difference_from_F0_per_cohort.csv.gz
"""
import os, sys, warnings
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from ext_common import COHORTS, NAMES, design_covariates, dl_scalar, bh
warnings.filterwarnings('ignore')
D1, REG, SIG, PRG, T9F, RMF, G2F, ME3F, K3F, OUT = sys.argv[4:14]; os.makedirs(OUT, exist_ok=True); pd.set_option('display.width', 250, 'display.max_rows', 400, 'display.max_columns', 40); rng = np.random.default_rng(62)
G = pd.read_csv(D1, index_col=0); reg = pd.read_csv(REG, usecols=['source', 'target', 'weight']); sig = pd.read_csv(SIG); T9 = pd.read_csv(T9F); zc = lambda v: (v - v.mean()) / v.std()
SIGS = {r.signature: r.genes.split(';') for _, r in sig.iterrows()}; DT = sorted(set(T9.target)); S_, U_ = {}, {}
for acc in COHORTS:
    L, Z, md, cov = design_covariates(acc); nm = NAMES.reindex(Z.index).astype(str).values; Zs = Z.copy(); Zs.index = nm; Zs = Zs[~Zs.index.duplicated()]; keep = (md.fib.values - 1) >= 0; cols = {}
    r = reg[reg.target.isin(Zs.index)]; n_t = r.groupby('source').size(); tfs = n_t.index[n_t >= 10]
    for tf, g in r[r.source.isin(tfs)].groupby('source'): cols['TF|' + tf] = (Zs.loc[g.target.values].values * g.weight.values[:, None]).mean(0)
    for s, genes in SIGS.items():
        p = [g for g in genes if g in Zs.index]; U_.setdefault(s, {})[acc] = p
        if len(p) >= 4: cols['SIG|' + s] = Zs.loc[p].mean().values
    for g in DT:
        if g in Zs.index: cols['GENE|' + g] = Zs.loc[g].values
    d = pd.DataFrame(cols, index=Z.columns)[keep].apply(zc); d['stage'] = (md.fib.values - 1)[keep]; d['nas'] = md.nas.values.astype(float)[keep]; S_[acc] = d; print(acc, 'n', len(d), '| regulons', sum(c.startswith('TF|') for c in d), '| signatures', sum(c.startswith('SIG|') for c in d), '| target genes', sum(c.startswith('GENE|') for c in d), flush=True)
ALL = sorted(set().union(*[set(d.columns) for d in S_.values()]) - {'stage', 'nas'})


def fit(Y, X, j):
    """Coefficient j and its standard error for every column of Y."""
    XtXi = np.linalg.pinv(X.T @ X); B = XtXi @ X.T @ Y; R = Y - X @ B; df = len(Y) - np.linalg.matrix_rank(X); return B[j], np.sqrt((R ** 2).sum(0) / df * XtXi[j, j])


rows = []
for acc, d in S_.items():
    sc = [c for c in d.columns if c not in ('stage', 'nas')]; Y = d[sc].values; st = d.stage.values; one = np.ones(len(d)); add = lambda q, b, s, n: rows.extend({'cohort': acc, 'score': c, 'quantity': q, 'estimate': b_, 'se': s_, 'n': n} for c, b_, s_ in zip(sc, b, s))
    if (st < 2).sum() >= 5 and (st > 2).sum() >= 5: b, s = fit(Y, np.column_stack([one, st, np.maximum(st - 2, 0)]), 2); add('change of slope at F2', b, s, len(d))
    for q, lo, hi in [('early slope', 0, 2), ('late slope', 2, 4)]:
        k = (st >= lo) & (st <= hi)
        if k.sum() >= 20 and len(set(st[k])) >= 2: b, s = fit(Y[k], np.column_stack([one[k], st[k]]), 1); add(q, b, s, int(k.sum()))
    b, s = fit(Y, np.column_stack([one, st, d.nas.values]), 2); add('NAS at equal stage', b, s, len(d)); n_s = pd.Series(st).value_counts()
    if n_s.get(0, 0) >= 3:
        for s_ in [x for x in (1, 2, 3, 4) if n_s.get(x, 0) >= 3]:
            a, b0 = Y[st == s_], Y[st == 0]; add(f'F{s_} minus F0', a.mean(0) - b0.mean(0), np.sqrt(a.var(0, ddof=1) / len(a) + b0.var(0, ddof=1) / len(b0)), len(a) + len(b0))
PC = pd.DataFrame(rows); pooled = []
for (c, q), g in PC.groupby(['score', 'quantity'], sort=False):
    if len(g) >= 3: B, S, P = dl_scalar(g.estimate.values, g.se.values); pooled.append({'score': c, 'quantity': q, 'estimate': B, 'se': S, 'P': P, 'cohorts': len(g), 'same sign': int((np.sign(g.estimate) == np.sign(B)).sum())})
PO = pd.DataFrame(pooled); PO['kind'] = PO.score.str.split('|').str[0]; PO['name'] = PO.score.str.split('|').str[1]; PO['q'] = np.nan
for _, ix in PO.groupby(['kind', 'quantity']).groups.items(): PO.loc[ix, 'q'] = bh(PO.loc[ix, 'P'].values)
W = PO.pivot(index='score', columns='quantity', values='estimate'); WP = PO.pivot(index='score', columns='quantity', values='P'); WQ = PO.pivot(index='score', columns='quantity', values='q'); WS = PO.pivot(index='score', columns='quantity', values='se')


def phase(c, use_q):
    T_ = WQ if use_q else WP; e, l = W.at[c, 'early slope'], W.at[c, 'late slope']; se_, sl = T_.at[c, 'early slope'] < 0.05, T_.at[c, 'late slope'] < 0.05
    if np.isnan(e) or np.isnan(l): return 'not estimated'
    return 'both segments' if se_ and sl and e * l > 0 else 'opposite signs' if se_ and sl else 'early segment' if se_ else 'late segment' if sl else 'neither'


def table(kind, use_q):
    ix = [c for c in W.index if c.startswith(kind + '|')]; t = pd.DataFrame({'name': [c.split('|')[1] for c in ix]}, index=ix)
    for q, lab in [('early slope', 'early slope (F0 to F2), SD per stage'), ('late slope', 'late slope (F2 on), SD per stage'), ('change of slope at F2', 'change of slope at F2'), ('NAS at equal stage', 'NAS at equal stage, SD per point')]:
        t[lab] = W.loc[ix, q].round(3); t[lab.split(',')[0].split(' (')[0] + ' | 95% interval'] = ['%.2f to %.2f' % (b - 1.96 * s, b + 1.96 * s) if b == b else '' for b, s in zip(W.loc[ix, q], WS.loc[ix, q])]; t[lab.split(',')[0].split(' (')[0] + ' | P'] = WP.loc[ix, q].map(lambda p: float('%.3g' % p) if p == p else np.nan); t[lab.split(',')[0].split(' (')[0] + ' | q'] = WQ.loc[ix, q].round(4)
    t['slope detected in'] = [phase(c, use_q) for c in ix]; return t


RM = pd.read_csv(RMF, index_col=0).dropna(subset=['gene_name']).drop_duplicates('gene_name').set_index('gene_name'); ts = RM['bariatric surgery, NASH resolved | t'].dropna(); G2 = pd.read_csv(G2F, index_col=0)
BP1 = table('TF', True); BP1['targets (median over cohorts)'] = [int(np.median([(reg[reg.source == n].target.isin(NAMES.values)).sum()])) for n in BP1.name]; BP1['regulon activity after surgery (t, step 53)'] = G2['Change after surgery'].reindex(BP1.name).values; BP1['regulon activity, RNA activity component (t, step 53)'] = G2['RNA, activity (NAS adj.)'].reindex(BP1.name).values
BP1 = BP1.sort_values('change of slope at F2'); BP1.to_csv(f'{OUT}/Table_BP1_regulons_by_phase.csv', index=False); print('\nregulons, segment in which a slope is detected (q < 0.05):', BP1['slope detected in'].value_counts().to_dict(), '| change of slope at F2 with q < 0.05: %d of %d regulons (P < 0.05: %d)' % ((BP1['change of slope at F2 | q'] < 0.05).sum(), len(BP1), (BP1['change of slope at F2 | P'] < 0.05).sum()), flush=True)
sh = lambda t, c: t[['name', 'early slope (F0 to F2), SD per stage', 'early slope | q', 'late slope (F2 on), SD per stage', 'late slope | q', 'change of slope at F2', 'change of slope at F2 | P', 'NAS at equal stage, SD per point', 'NAS at equal stage | q', 'slope detected in'] + c]
for ph in ['early segment', 'late segment', 'both segments', 'opposite signs']:
    t = BP1[BP1['slope detected in'] == ph]; t = t.reindex(t['early slope (F0 to F2), SD per stage'].abs().add(t['late slope (F2 on), SD per stage'].abs()).sort_values(ascending=False).index).head(14); print('\n' + ph); print(sh(t, ['regulon activity after surgery (t, step 53)']).to_string(index=False), flush=True)
BP2 = table('SIG', False); rev = []
for n in BP2.name:
    g = [x for x in SIGS[n] if x in ts.index]; m = ts[g].mean(); nul = np.array([ts.values[rng.choice(len(ts), len(g), replace=False)].mean() for _ in range(5000)]); rev.append((len(g), m, (1 + (np.abs(nul - ts.mean()) >= abs(m - ts.mean())).sum()) / 5001))
BP2['genes present (median over cohorts)'] = [int(np.median([len(U_[n][a]) for a in COHORTS])) for n in BP2.name]; BP2['group'] = sig.set_index('signature').group.reindex(BP2.name).values; BP2['after surgery: genes'], BP2['after surgery: mean paired t'], BP2['after surgery: P against random gene sets'] = zip(*rev); BP2['after surgery: mean paired t'] = BP2['after surgery: mean paired t'].round(2); BP2['after surgery: P against random gene sets'] = BP2['after surgery: P against random gene sets'].map(lambda p: float('%.3g' % p))
BP2.to_csv(f'{OUT}/Table_BP2_signatures_by_phase.csv', index=False); print('\nsignatures | change of slope at F2 with q < 0.05: %d of %d (P < 0.05: %d)' % ((BP2['change of slope at F2 | q'] < 0.05).sum(), len(BP2), (BP2['change of slope at F2 | P'] < 0.05).sum())); print(sh(BP2, ['after surgery: mean paired t', 'after surgery: P against random gene sets']).to_string(index=False), flush=True)
BP4 = table('GENE', False); BP4['after surgery: paired t'] = ts.reindex(BP4.name).round(2).values; BP4 = T9[['drug', 'status', 'target', 'action']].merge(BP4, left_on='target', right_on='name', how='left').drop(columns='name'); BP4.to_csv(f'{OUT}/Table_BP4_drug_targets_by_phase.csv', index=False)
print('\ndrug targets'); print(BP4[['drug', 'status', 'target', 'early slope (F0 to F2), SD per stage', 'early slope | P', 'late slope (F2 on), SD per stage', 'late slope | P', 'NAS at equal stage, SD per point', 'NAS at equal stage | P', 'slope detected in', 'after surgery: paired t']].to_string(index=False), flush=True)
d0 = PO[PO.quantity.str.contains('minus F0')].copy(); d0['95% interval'] = ['%.2f to %.2f' % (b - 1.96 * s, b + 1.96 * s) for b, s in zip(d0.estimate, d0.se)]; d0.round(4).to_csv(f'{OUT}/Table_BP6_difference_from_F0.csv', index=False); PC[PC.quantity.str.contains('minus F0')].round(4).to_csv(f'{OUT}/Table_BP7_difference_from_F0_per_cohort.csv.gz', index=False)

# ---------- fixed and reversible, by component ----------
Gn = G.drop_duplicates('gene_name').set_index('gene_name'); ME = pd.read_csv(ME3F, index_col=0).dropna(subset=['gene_name']).drop_duplicates('gene_name').set_index('gene_name'); K3 = pd.read_csv(K3F, index_col=0).dropna(subset=['gene_name']).drop_duplicates('gene_name').set_index('gene_name'); rows = []
fdr_s = RM['bariatric surgery, NASH resolved | FDR']
LAY = [('promoter methylation, advanced fibrosis (opposite to RNA expected)', -ME['promoter advanced fibrosis, not adjusted | mean t']), ('promoter methylation, advanced fibrosis, adjusted for cell-type scores', -ME['promoter advanced fibrosis, adjusted | mean t']), ('promoter H3K27ac, fibrosis stage', K3['promoter fibrosis stage, not adjusted | t']), ('promoter H3K27ac, fibrosis stage, adjusted', K3['promoter fibrosis stage, adjusted | t']),
       ('promoter H3K27ac, NAS', K3['promoter NAS, not adjusted | t']), ('promoter H3K27ac, NAS, adjusted', K3['promoter NAS, adjusted | t']), ('change after bariatric surgery (reversal: opposite to RNA)', -ts)]
for comp, zcol, rcol in [('composition (stage, not adjusted)', 'U_fib_z', 'U_fib_robust'), ('activity (NAS, composition-adjusted)', 'A_nas_z', 'A_nas_robust')]:
    genes = Gn.index[Gn[rcol].astype(bool)]
    for lab, v in LAY:
        k = genes.intersection(v.dropna().index); s = np.sign(Gn.loc[k, zcol]) * v[k]; same = int((s > 0).sum()); rows.append({'robust genes of the component': comp, 'layer': lab, 'genes with data': len(k), 'genes in the expected direction': same, 'in the expected direction (%)': round(100 * same / len(k), 1), 'in the expected direction with FDR < 0.05 (genes)': int(((s > 0) & (fdr_s.reindex(k) < 0.05)).sum()) if lab.startswith('change after') else np.nan, 'in the expected direction with FDR < 0.05 (%)': round(100 * float(((s > 0) & (fdr_s.reindex(k) < 0.05)).mean()), 1) if lab.startswith('change after') else np.nan, 'sign test P': float('%.3g' % stats.binomtest(same, len(k)).pvalue), 'median signed statistic': round(float(s.median()), 2), 'with signed statistic above 2 (%)': round(100 * float((s > 2).mean()), 1)})
BP3 = pd.DataFrame(rows); BP3.to_csv(f'{OUT}/Table_BP3_fixed_and_reversible_by_component.csv', index=False); print('\nfixed and reversible'); print(BP3.to_string(index=False), flush=True)

# ---------- programmes and drugs ----------
pr = pd.read_csv(PRG).fillna(''); rows = []
for _, r in pr.iterrows():
    t = (BP2 if r.kind == 'signature' else BP1); t = t[t.name == r.programme]
    if not len(t): rows.append({'programme': r.programme, 'kind': r.kind, 'slope detected in': 'not estimated', 'drugs acting on it': r['drugs acting on it'], 'drugs stopped or not approved': r.get('drugs stopped or not approved', ''), 'how': r.how}); continue
    t = t.iloc[0]; rows.append({'programme': r.programme, 'kind': r.kind, 'early slope': t['early slope (F0 to F2), SD per stage'], 'early slope | P': t['early slope | P'], 'late slope': t['late slope (F2 on), SD per stage'], 'late slope | P': t['late slope | P'], 'NAS at equal stage': t['NAS at equal stage, SD per point'], 'NAS at equal stage | P': t['NAS at equal stage | P'], 'slope detected in': t['slope detected in'],
                                'after surgery (mean paired t of the genes, or regulon t)': t['after surgery: mean paired t'] if r.kind == 'signature' else t['regulon activity after surgery (t, step 53)'], 'drugs acting on it': r['drugs acting on it'], 'drugs stopped or not approved': r.get('drugs stopped or not approved', ''), 'how': r.how})
BP5 = pd.DataFrame(rows); BP5.to_csv(f'{OUT}/Table_BP5_programmes_and_drugs.csv', index=False); print('\nprogrammes and drugs'); print(BP5.drop(columns='how').to_string(index=False)); print('DONE')
