"""64b — Approved indications of the approved drugs that act on a robust gene (second input of step 64).

For every approved drug of Table_RP0, the indications that Open Targets lists at the stage APPROVAL, with their therapeutic areas.
A drug whose approved indications are all cancers is marked "oncology only": step 64 keeps it in the tables and leaves it out of the
figure. The client is ext_opentargets.open_targets_graphql, as in 64a. The table it writes is in the repository.

Usage: python 64b_open_targets_indications_of_candidates.py <Table_RP0> <outdir>
"""
import os, sys, pandas as pd
from ext_opentargets import open_targets_graphql
RP0, OUT = sys.argv[1:3]; os.makedirs(OUT, exist_ok=True); D = pd.read_csv(RP0); ids = sorted(set(D.chembl_id[D['highest stage of the drug'] == 'APPROVAL'])); print(len(ids), flush=True)
F = '{ name indications{ rows{ maxClinicalStage disease{ name therapeuticAreas{ name } } } } }'; rows = []; N = 15; CA = 'cancer or benign tumor'
for i in range(0, len(ids), N):
    b = ids[i:i + N]; r = open_targets_graphql('query{ ' + ' '.join('d%d: drug(chemblId:"%s")%s' % (j, x, F) for j, x in enumerate(b)) + ' }')
    for j, x in enumerate(b):
        d = (r.get('data') or {}).get('d%d' % j)
        if d is None: rows.append({'chembl_id': x, 'drug': '', 'approved indications (number)': None}); continue
        ap = [k for k in d['indications']['rows'] if k['maxClinicalStage'] == 'APPROVAL']; non = sorted({k['disease']['name'] for k in ap if CA not in [t['name'] for t in k['disease']['therapeuticAreas']]})
        rows.append({'chembl_id': x, 'drug': d['name'], 'approved indications (number)': len(ap), 'approved indications that are not cancers (number)': len(non), 'oncology only': bool(ap) and not non, 'approved indications that are not cancers': '; '.join(non[:6])})
    if i % 150 == 0: print(i, flush=True)
T = pd.DataFrame(rows); T.to_csv(f'{OUT}/Table_RP0b_approved_indications_of_the_drugs.csv', index=False); print('DONE', len(T), 'oncology only', int(T['oncology only'].sum()), '| no approved indication listed', int((T['approved indications (number)'] == 0).sum()))
