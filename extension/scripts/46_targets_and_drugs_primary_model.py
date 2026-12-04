"""46 — Therapeutic targets and drugs on the two axes of the primary model.

(1) Where the targets of drugs in clinical development for MASLD/MASH sit: share of targets (phase 2 or later, Open Targets,
    Table_E0 of block 5) among the composition genes and among the activity genes, against all tested genes (Fisher).
(2) Drug by drug: axis of each target, direction of its expression in disease and whether the drug acts against that direction
    (inhibitor of a gene that rises, agonist of a gene that falls).
(3) Candidate targets on the activity axis: robust in the primary model, with the independent lines of support collected so far
        stable     keeps the robust label in all eight leave-one-cohort-out rounds (step 40)
        reversal   moves against the disease direction after bariatric surgery or diet, paired, FDR < 0.05 (step 41)
        genetics   verdict 'supported' or 'suggestive' in the gene-by-gene review (step 42), with the direction for ALT, MASLD or
                   liver fat (a hypothesis of mediation, not evidence of benefit from intervention)
        druggable  small-molecule or antibody tractability, or a drug in any indication (Open Targets, Table_E3 of block 5)
        serum      protein that changes in serum with semaglutide (Table_P4 of block 7)
    Genes are ranked by the number of lines of support; nothing is fitted here.

Usage: python 46_targets_and_drugs_primary_model.py <primary Table_D1> <primary Table_R5.csv.gz> <primary Table_X1> <Table_E0> <Table_E3>
              <Table_B1_GSE83452_per_gene.csv.gz of step 41> <Table_F7 of step 42> <Table_P4 of block 7> <outdir>
Output: Table_T4_drug_targets_enrichment.csv, Table_T5_drug_targets_on_axes.csv, Table_T6_activity_candidates_ranked.csv, Table_T7_semaglutide_serum_proteins_on_axes.csv
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats

D1, R5, X1, E0, E3, B1, F7, P4, OUT = sys.argv[1:10]; os.makedirs(OUT, exist_ok=True)
G = pd.read_csv(D1, index_col=0); S = pd.read_csv(R5, index_col=0); M = pd.read_csv(X1).set_index('gene_id'); drugs = pd.read_csv(E0); T3 = pd.read_csv(E3, index_col=0); B = pd.read_csv(B1, index_col=0); GEN = pd.read_csv(F7).fillna(''); SEM = pd.read_csv(P4)
late = drugs[drugs.stage.isin(['PHASE_2', 'PHASE_2_3', 'PHASE_3', 'APPROVAL']) & drugs.disease.isin(['MASLD', 'MASH'])]
comp, act = G.U_fib_robust.astype(bool), G.A_nas_robust.astype(bool); stable = S[(S.axis == 'A_nas') & (S.leave_one_out_rounds_robust == 8)].index

# ---------- (1) enrichment ----------
rows = []
for lab, ids in [('targets of drugs in phase 2 or later for MASLD/MASH', set(late.gene_id)), ('targets of phase 3 or approved drugs for MASLD/MASH', set(late.gene_id[late.stage.isin(['PHASE_3', 'APPROVAL'])]))]:
    t = G.index.isin(ids)
    for ax, mask in [('composition (fibrosis stage, not adjusted)', comp), ('activity (NAS, composition-adjusted)', act)]:
        a, b_, c, d = int((t & mask).sum()), int((t & ~mask).sum()), int((~t & mask).sum()), int((~t & ~mask).sum()); o, p = stats.fisher_exact([[a, b_], [c, d]])
        rows.append({'reference set': lab, 'targets among the tested genes': int(t.sum()), 'axis': ax, 'targets on the axis': a, 'share of targets (%)': round(100 * a / max(t.sum(), 1), 1), 'share of all tested genes (%)': round(100 * mask.mean(), 1), 'odds ratio': round(o, 2), 'Fisher P': p})
T4 = pd.DataFrame(rows); T4.to_csv(f'{OUT}/Table_T4_drug_targets_enrichment.csv', index=False); pd.set_option('display.width', 250, 'display.max_colwidth', 80, 'display.max_rows', 200); print(T4.to_string(index=False), flush=True)

# ---------- (2) drug by drug ----------
def axis_of(g):
    if g not in G.index: return 'not tested (low expression, or a marker gene)'
    r = G.loc[g]; a = []
    if r.A_nas_robust: a.append('activity ' + ('up' if r.A_nas_z > 0 else 'down'))
    if r.U_fib_robust: a.append('composition ' + ('up' if r.U_fib_z > 0 else 'down'))
    if r.A_fib_robust: a.append('fibrosis within composition ' + ('up' if r.A_fib_z > 0 else 'down'))
    return '; '.join(a) if a else 'on neither axis'
INH = ('INHIBITOR', 'ANTAGONIST', 'BLOCKER', 'NEGATIVE', 'ANTISENSE', 'RNAI', 'DEGRADER'); AGO = ('AGONIST', 'ACTIVATOR', 'POSITIVE', 'OPENER')
rows = []
for (sym, gid), d in late.groupby(['symbol', 'gene_id']):
    act_ = sorted(set(d.action.astype(str).str.upper())); ax = axis_of(gid); z = G.loc[gid] if gid in G.index else None; sense = ''
    if z is not None and (z.A_nas_robust or z.U_fib_robust):
        up = (z.A_nas_z if z.A_nas_robust else z.U_fib_z) > 0; inh = any(any(k in a for k in INH) for a in act_); ago = any(any(k in a for k in AGO) for a in act_)
        sense = 'against the disease direction' if (up and inh and not ago) or (not up and ago and not inh) else 'with the disease direction' if (up and ago and not inh) or (not up and inh and not ago) else 'mixed actions'
    rows.append({'target': sym, 'drugs (highest stage first)': '; '.join(d.sort_values('stage', ascending=False).drug.drop_duplicates().head(4)), 'highest stage': sorted(d.stage, key=['PHASE_2', 'PHASE_2_3', 'PHASE_3', 'APPROVAL'].index)[-1], 'action': '; '.join(a.lower() for a in act_), 'axis in the liver': ax,
                 'activity z': round(z.A_nas_z, 1) if z is not None else np.nan, 'composition z': round(z.U_fib_z, 1) if z is not None else np.nan, 'drug action relative to expression in disease': sense})
T5 = pd.DataFrame(rows).sort_values(['axis in the liver', 'target']); T5.to_csv(f'{OUT}/Table_T5_drug_targets_on_axes.csv', index=False)
print(T5['axis in the liver'].str.replace(r' (up|down)', '', regex=True).value_counts().to_string()); print(T5[T5['axis in the liver'].str.contains('activity')].to_string(index=False)); print(T5[T5['drug action relative to expression in disease'] != '']['drug action relative to expression in disease'].value_counts().to_string(), flush=True)

# ---------- (3) candidates on the activity axis ----------
C = G[act][['gene_name', 'A_nas_z', 'A_nas_lfc', 'U_fib_z', 'A_fib_z']].copy(); C['direction in disease'] = np.where(C.A_nas_z > 0, 'up', 'down'); C['module'] = M.module.reindex(C.index).fillna('').str.split(' ').str[0]      # cluster number only: the names of step 31 were written for the modules of step 21
C['stable'] = C.index.isin(stable); bs, di = 'follow-up minus baseline, bariatric surgery', 'follow-up minus baseline, diet'
for lab, k in [('surgery', bs), ('diet', di)]:
    t, q = B[k + ' | t'].reindex(C.index), B[k + ' | FDR'].reindex(C.index); C[f'{lab} t'] = t.round(2); C[f'reversed by {lab}'] = (q < 0.05) & (np.sign(t) == -np.sign(C.A_nas_z))
C['reversal'] = C['reversed by surgery'] | C['reversed by diet']
gv = GEN[GEN.verdict.isin(['supported', 'suggestive'])].groupby('gene').agg(verdict=('verdict', 'first'), reading=('reading', 'first')); C['genetics'] = C.gene_name.map(gv.verdict).fillna(''); C['genetic reading'] = C.gene_name.map(gv.reading).fillna('')
t3 = T3.reindex(C.index); C['tier (block 5)'] = t3.tier.fillna(''); C['drugs, any indication'] = t3.drugs_any.fillna('').str.split(';').str[:3].str.join('; '); C['drugs in MASLD/MASH'] = t3.drugs_MASLD_MASH.fillna('')
C['druggable'] = t3.SM.fillna('').str.contains('Approved Drug|Advanced Clinical|High-Quality Ligand|High-Quality Pocket') | t3.AB.fillna('').str.contains('Approved Drug|Advanced Clinical|UniProt loc high conf') | (C['drugs, any indication'] != '')
sm = SEM.set_index('protein')['serum change with semaglutide']; C['serum with semaglutide'] = C.gene_name.map(sm[~sm.index.duplicated()]).fillna(''); C['serum'] = C['serum with semaglutide'] != ''
C['lines of support'] = C[['stable', 'reversal', 'druggable', 'serum']].sum(1) + (C.genetics != '')
T6 = C.sort_values(['lines of support', 'A_nas_z'], key=lambda s: -s.abs() if s.name == 'A_nas_z' else -s).drop(columns=['reversed by surgery', 'reversed by diet']); T6.round(3).to_csv(f'{OUT}/Table_T6_activity_candidates_ranked.csv')
print('activity genes', len(C), '| stable', int(C.stable.sum()), '| reversed by surgery or diet', int(C.reversal.sum()), '| genetics', int((C.genetics != '').sum()), '| druggable', int(C.druggable.sum()), '| serum', int(C.serum.sum())); print(C['lines of support'].value_counts().sort_index().to_string())
print(T6[T6['lines of support'] >= 3][['gene_name', 'direction in disease', 'A_nas_z', 'module', 'stable', 'surgery t', 'diet t', 'genetics', 'genetic reading', 'druggable', 'drugs, any indication', 'serum with semaglutide', 'lines of support']].to_string(index=False), flush=True)

# ---------- semaglutide serum proteins on the axes of the primary model ----------
sid = pd.Series(G.index, index=G.gene_name); sid = sid[~sid.index.duplicated()]; rows = []
for ch, d in SEM.groupby('serum change with semaglutide'):
    ids = sid.reindex(d.protein).dropna().values
    for ax in ['A_nas_z', 'U_fib_z']:
        z = G.loc[ids, ax].dropna(); rows.append({'serum change with semaglutide': ch, 'axis': 'activity' if ax == 'A_nas_z' else 'composition', 'proteins tested in liver': len(z), 'median z': round(z.median(), 2), 'z > 0': int((z > 0).sum()), 'sign test P': stats.binomtest(int((z > 0).sum()), len(z)).pvalue,
                                                  'against all other genes, Mann-Whitney P': stats.mannwhitneyu(z, G[ax].drop(ids).dropna()).pvalue, 'robust on the axis': int(G.loc[ids, ax.replace('_z', '_robust')].sum())})
T7 = pd.DataFrame(rows); T7.to_csv(f'{OUT}/Table_T7_semaglutide_serum_proteins_on_axes.csv', index=False); print(T7.to_string(index=False)); print('DONE')
