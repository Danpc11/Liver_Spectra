"""64a — Drugs that Open Targets lists, in any disease, for every robust gene of the primary model (input of step 64).

One GraphQL query per 20 targets to the Open Targets Platform (field drugAndClinicalCandidates of each target: drug, type, highest
clinical stage and action on that target). The client is ext_opentargets.open_targets_graphql (the table in the repository was written on 2026-12-05 with
an equivalent client; a new query reads the current release of the Platform). The table it writes is in the repository
(results/rerun/b64/Table_RP0_open_targets_drugs_of_robust_genes.csv), so step 64 runs without this script.

Usage: python 64a_open_targets_drugs_of_robust_genes.py <primary Table_D1> <outdir>
"""
import json, os, pandas as pd, sys
from ext_opentargets import open_targets_graphql
D1, OUT = sys.argv[1:3]; os.makedirs(OUT, exist_ok=True)
g=pd.read_csv(D1,index_col=0)
ids=list(g.index[g.A_nas_robust.astype(bool)|g.U_fib_robust.astype(bool)]); print(len(ids),flush=True)
F='{ id approvedSymbol drugAndClinicalCandidates{ count rows{ maxClinicalStage drug{ id name drugType maximumClinicalStage mechanismsOfAction{ rows{ actionType targets{ id } } } } } } }'
rows=[]; bad=[]; N=20
for i in range(0,len(ids),N):
    b=ids[i:i+N]; q='query{ '+' '.join('t%d: target(ensemblId:"%s")%s'%(j,x,F) for j,x in enumerate(b))+' }'
    try:
        r=open_targets_graphql(q)
    except Exception as e:
        print('STOP',i,repr(e)[:300],flush=True); bad+=ids[i:]; break
    if r.get('errors'): print('ERR',i,str(r['errors'])[:300],flush=True)
    for j,x in enumerate(b):
        t=(r.get('data') or {}).get('t%d'%j)
        if t is None: bad.append(x); continue
        for row in t['drugAndClinicalCandidates']['rows']:
            d=row['drug']; acts=sorted({m['actionType'] for m in d['mechanismsOfAction']['rows'] if any(tt['id']==x for tt in m['targets'])})
            rows.append({'gene_id':x,'symbol':t['approvedSymbol'],'drug':d['name'],'chembl_id':d['id'],'drug type':d['drugType'],'highest stage of the drug':d['maximumClinicalStage'],'highest stage for this target':row['maxClinicalStage'],'action on this target':';'.join(acts)})
    if i%200==0: print(i,len(rows),flush=True)
pd.DataFrame(rows).to_csv(f'{OUT}/Table_RP0_open_targets_drugs_of_robust_genes.csv',index=False); json.dump({'date':str(pd.Timestamp.today().date()),'targets queried':len(ids),'targets without an answer':bad},open(f'{OUT}/Table_RP0_query.json','w')); print('DONE',len(rows),len(bad))
