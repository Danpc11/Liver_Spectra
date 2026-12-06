"""64 — Drugs approved for other diseases whose target is a robust gene of either component (repositioning candidates).

Step 60 places a curated list of drugs. This step starts from the genes: for every robust gene of the activity component (NAS at
equal stage and cell mixture) and of the remodelling component (stage, not adjusted; "composition" in the tables), the drugs that
Open Targets lists for that target in any disease (Table_RP0, written by 64a_open_targets_drugs_of_robust_genes.py).
A drug-target pair is a candidate when
    the drug is approved in some indication (highest clinical stage of the drug: APPROVAL),
    its action on the target has a direction (inhibitor-like or activator-like), and
    the action goes against the direction of the gene in disease: an inhibitor of a gene that rises, an activator of a gene that falls.
For the remodelling component only the genes that rise count: they are genes of the cells of the fibrotic niche. The remodelling
genes that fall are mostly hepatocyte genes that fall with the loss of the hepatocyte programme, and an agonist of one of them does
not act on the cause; they are listed in RP1 with candidate = False.
Drugs with a trial in MASLD or MASH in Open Targets (Table_E0 of block 5) or in the curated list of step 60 are marked, not removed.
Support collected per target: change after bariatric surgery (paired t and FDR, step 52). Nothing is fitted or tested here: the
table says which approved drugs act on a robust gene against its direction. It is a list of hypotheses, not evidence of benefit.

Drugs whose approved indications are all cancers (Table_RP0b, written by 64b) are marked "oncology only": they stay in RP1 and are
counted apart in RP2, and the figure shows the targets that have a drug outside oncology.

Usage: python 64_repositioning_candidates.py <primary Table_D1> <Table_RP0> <Table_RP0b> <Table_E0 of block 5> <Table_T9 of step 60> <Table_RM3 of step 52> <outdir>
Output: Table_RP1_approved_drug_target_pairs.csv, Table_RP2_repositioning_candidates_per_target.csv
"""
import os, sys
import numpy as np, pandas as pd
D1, RP0, RP0B, E0, T9F, RM3, OUT = sys.argv[1:8]; os.makedirs(OUT, exist_ok=True); pd.set_option('display.width', 250, 'display.max_rows', 300, 'display.max_columns', 30, 'display.max_colwidth', 90)
G = pd.read_csv(D1, index_col=0); D = pd.read_csv(RP0).fillna({'action on this target': ''}); E = pd.read_csv(E0); T9 = pd.read_csv(T9F); RM = pd.read_csv(RM3, index_col=0); ONC = pd.read_csv(RP0B).set_index('chembl_id')['oncology only'].fillna(False).astype(bool)
DOWN = {'INHIBITOR', 'ANTAGONIST', 'BLOCKER', 'NEGATIVE ALLOSTERIC MODULATOR', 'INVERSE AGONIST', 'ALLOSTERIC ANTAGONIST', 'ANTISENSE INHIBITOR', 'RNAI INHIBITOR', 'DEGRADER', 'DISRUPTING AGENT', 'NEGATIVE MODULATOR'}
UP = {'AGONIST', 'PARTIAL AGONIST', 'ACTIVATOR', 'POSITIVE ALLOSTERIC MODULATOR', 'POSITIVE MODULATOR', 'OPENER'}
def sense(a):
    s = set(a.split(';')) if a else set(); d, u = bool(s & DOWN), bool(s & UP)
    return 'lowers' if d and not u else 'raises' if u and not d else ''
D['sense of the action'] = D['action on this target'].map(sense); masld = set(E.drug.str.upper()) | {n.strip().upper() for x in T9.drug for n in x.replace(' or ', ';').split(';')}
A = D[D['highest stage of the drug'] == 'APPROVAL'].copy(); rows = []
for _, r in A.iterrows():
    g = G.loc[r.gene_id]
    for comp, zc, rc in [('activity', 'A_nas_z', 'A_nas_robust'), ('remodelling', 'U_fib_z', 'U_fib_robust')]:
        if not bool(g[rc]): continue
        z = g[zc]; against = (r['sense of the action'] == 'lowers' and z > 0) or (r['sense of the action'] == 'raises' and z < 0)
        rows.append({'target': r.symbol, 'gene_id': r.gene_id, 'component': comp, 'z of the component (8 cohorts)': round(z, 2), 'direction in disease': 'up' if z > 0 else 'down', 'drug': r.drug, 'chembl_id': r.chembl_id, 'drug type': r['drug type'], 'action on this target': r['action on this target'], 'sense of the action': r['sense of the action'],
                     'oncology only': bool(ONC.get(r.chembl_id, False)), 'action against the direction of the gene': against, 'candidate': bool(against and not (comp == 'remodelling' and z < 0)), 'trial in MASLD or MASH (Open Targets) or in the curated list': r.drug.upper() in masld or any(r.drug.upper().startswith(m + ' ') for m in masld)})
RP1 = pd.DataFrame(rows); ts, fdr = RM['bariatric surgery, NASH resolved | t'], RM['bariatric surgery, NASH resolved | FDR']
RP1['after bariatric surgery: paired t'] = ts.reindex(RP1.gene_id).round(2).values; RP1['after bariatric surgery: FDR'] = fdr.reindex(RP1.gene_id).map(lambda p: float('%.3g' % p) if p == p else np.nan).values
RP1.to_csv(f'{OUT}/Table_RP1_approved_drug_target_pairs.csv', index=False)
# Salts, esters and hydrates of one drug count once: drop trailing words that name the form, not the drug. (Up to ext-v0.34.0 the
# first word was kept, which merged different drugs, SODIUM NITROPRUSSIDE and SODIUM OXYBATE, and cut METHYLENE BLUE to METHYLENE.)
FORM = {'HYDROCHLORIDE', 'DIHYDROCHLORIDE', 'HYDROBROMIDE', 'SODIUM', 'DISODIUM', 'TETRASODIUM', 'POTASSIUM', 'DIPOTASSIUM', 'CALCIUM',
        'MAGNESIUM', 'SULFATE', 'MESYLATE', 'DIMESYLATE', 'ESYLATE', 'BESYLATE', 'TOSYLATE', 'DITOSYLATE', 'MALEATE', 'DIMALEATE', 'CITRATE',
        'TARTRATE', 'BITARTRATE', 'FUMARATE', 'PHOSPHATE', 'DIPHOSPHATE', 'ACETATE', 'BENZOATE', 'SUCCINATE', 'LACTATE', 'PAMOATE',
        'TROMETHAMINE', 'XINAFOATE', 'TRIFENATATE', 'HYCLATE', 'LYSINE', 'ARGININE', 'EPOLAMINE', 'S-MALATE', 'CYPIONATE', 'VALERATE',
        'PIVALATE', 'ANHYDROUS', 'MONOHYDRATE', 'HEMIHYDRATE', 'DIHYDRATE', 'POLISTIREX'}
FORM2 = (' FUMARIC ACID', ' DIMETHYL SULFOXIDE', ' LAURYL SULFATE')


def base(n):
    n = n.upper()
    for f in FORM2:
        if n.endswith(f):
            n = n[:-len(f)]
    w = n.split()
    while len(w) > 1 and w[-1] in FORM:
        w = w[:-1]
    return ' '.join(w)


C = RP1[RP1.candidate]; rows = []
for (t, comp), d in C.groupby(['target', 'component']):
    names = sorted({base(n) for n in d.drug[~d['oncology only']]}) + sorted({base(n) for n in d.drug[d['oncology only']]} - {base(n) for n in d.drug[~d['oncology only']]}); nonc = len({base(n) for n in d.drug[~d['oncology only']]}); new = sorted({base(n) for n in d.drug[~d['trial in MASLD or MASH (Open Targets) or in the curated list']]}); f = d.iloc[0]
    rev = f['after bariatric surgery: paired t']; rows.append({'target': t, 'component': comp, 'z of the component (8 cohorts)': f['z of the component (8 cohorts)'], 'direction in disease': f['direction in disease'], 'sense of the drugs': f['sense of the action'], 'approved drugs (number)': len(names), 'of them, outside oncology': nonc, 'approved drugs': '; '.join(names[:8]) + (' ...' if len(names) > 8 else ''),
                 'of them, without a trial in MASLD or MASH': len(new), 'after bariatric surgery: paired t': rev, 'after bariatric surgery: FDR': f['after bariatric surgery: FDR'], 'moves against the disease direction after surgery (FDR < 0.05)': bool(rev == rev and np.sign(rev) == -np.sign(f['z of the component (8 cohorts)']) and f['after bariatric surgery: FDR'] < 0.05)})
RP2 = pd.DataFrame(rows); RP2 = RP2.reindex(RP2['z of the component (8 cohorts)'].abs().sort_values(ascending=False).index).sort_values('component', kind='stable').reset_index(drop=True); RP2.to_csv(f'{OUT}/Table_RP2_repositioning_candidates_per_target.csv', index=False)
nA, nR = int(G.A_nas_robust.astype(bool).sum()), int(G.U_fib_robust.astype(bool).sum()); hasd = set(D.gene_id); app = set(A.gene_id)
print('robust genes | activity %d, remodelling %d | with any drug in Open Targets: %d and %d | with an approved drug: %d and %d' % (nA, nR, len(hasd & set(G.index[G.A_nas_robust.astype(bool)])), len(hasd & set(G.index[G.U_fib_robust.astype(bool)])), len(app & set(G.index[G.A_nas_robust.astype(bool)])), len(app & set(G.index[G.U_fib_robust.astype(bool)]))))
print('approved drug-target pairs %d | action with a direction %d | against the direction of the gene %d | candidates %d' % (len(RP1), (RP1['sense of the action'] != '').sum(), RP1['action against the direction of the gene'].sum(), RP1.candidate.sum()))
for comp in ['activity', 'remodelling']:
    t = RP2[RP2.component == comp]; print('\n%s: %d targets, %d drugs (%d without a trial in MASLD or MASH) | up %d, down %d | reversed by surgery %d' % (comp, len(t), C[C.component == comp].drug.map(base).nunique(), C[(C.component == comp) & ~C['trial in MASLD or MASH (Open Targets) or in the curated list']].drug.map(base).nunique(), (t['direction in disease'] == 'up').sum(), (t['direction in disease'] == 'down').sum(), t['moves against the disease direction after surgery (FDR < 0.05)'].sum()))
    print('targets with a drug outside oncology: %d' % (t['of them, outside oncology'] > 0).sum()); print(t.drop(columns=['component', 'after bariatric surgery: FDR']).to_string(index=False))
print('DONE')
