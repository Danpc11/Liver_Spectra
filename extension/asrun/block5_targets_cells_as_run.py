"""Cells 31-36 of the recorded session (asrun/session_record.ipynb), verbatim and in the order they ran.
Not refactored and not re-run as a script: paths point to the scratch folder of the session and some cells call public services
through the session's own clients. Kept as the exact record of how those tables were produced; see extension/README.md."""


# %% cell 31
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-chem-drug-research/skills/sci-chem-drug-research"
exec(open(SKILL_DIR + "/kernel.py").read())
import json
q='query($s:String!){ search(queryString:$s, entityNames:["disease"], page:{index:0,size:6}){ hits{ id name entity } } }'
for s in ['non-alcoholic fatty liver disease','non-alcoholic steatohepatitis','metabolic dysfunction-associated steatotic liver disease','liver fibrosis','cirrhosis of liver','alanine aminotransferase measurement','liver fat measurement']:
    r=open_targets_graphql(q,{'s':s}); print(s,'->',r.get('errors') or [(h['id'],h['name']) for h in r['data']['search']['hits']])
q2='''query($id:String!){ disease(efoId:$id){ id name associatedTargets(page:{index:0,size:3}){ count rows{ score datatypeScores{ id score } target{ id approvedSymbol } } }
  drugAndClinicalCandidates{ count rows{ maxClinicalStage drug{ id name drugType mechanismsOfAction{ rows{ actionType targets{ approvedSymbol } } } } } } } }'''
r=open_targets_graphql(q2,{'id':'EFO_0003095'}); print(r.get('errors')); d=(r.get('data') or {}).get('disease'); print(json.dumps(d,indent=None)[:1500] if d else d)
q3='''query($ids:[String!]!){ targets(ensemblIds:$ids){ id approvedSymbol tractability{ modality label value } geneticConstraint{ constraintType oe oeUpper score } drugAndClinicalCandidates{ count rows{ maxClinicalStage drug{ name } disease{ name } } } } }'''
r=open_targets_graphql(q3,{'ids':['ENSG00000198848','ENSG00000185000']}); print(r.get('errors')); print(json.dumps(r.get('data'))[:1800])


# %% cell 32
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-chem-drug-research/skills/sci-chem-drug-research"
exec(open(SKILL_DIR + "/kernel.py").read())
import json, os, pickle, pandas as pd, numpy as np, collections
C=os.environ['CS_WORKDIR']+'/.cache/'
DIS={'MASLD':'EFO_1001248','MASH':'MONDO_0007027','cirrhosis':'MONDO_0005155','liver_fat':'EFO_0010821','ALT':'OBA_2050062','fibrosis_measurement':'EFO_0010576'}
qa='query($id:String!,$i:Int!){ disease(efoId:$id){ id name associatedTargets(page:{index:$i,size:500}){ count rows{ score datatypeScores{ id score } target{ id approvedSymbol } } } } }'
qd='query($id:String!){ disease(efoId:$id){ drugAndClinicalCandidates{ count rows{ maxClinicalStage drug{ id name drugType mechanismsOfAction{ rows{ actionType targets{ id approvedSymbol } } } } } } } }'
OT={'assoc':{},'drugs':{}}
for k,i in DIS.items():
    rows=[]; cnt=None
    for pg in range(6):
        r=open_targets_graphql(qa,{'id':i,'i':pg})
        if r.get('errors') or not r['data']['disease']: print(k,'ERR',r.get('errors')); break
        a=r['data']['disease']['associatedTargets']; cnt=a['count']; rows+=a['rows']
        if len(a['rows'])<500: break
    df=pd.DataFrame([{'gene_id':x['target']['id'],'symbol':x['target']['approvedSymbol'],'score':x['score'],**{d['id']:d['score'] for d in x['datatypeScores']}} for x in rows]); OT['assoc'][k]=df
    print(k,i,'| name:',r['data']['disease']['name'] if r.get('data') and r['data']['disease'] else None,'| count',cnt,'retrieved',len(df),'| datatypes:',[c for c in df.columns if c not in ('gene_id','symbol','score')])
    r=open_targets_graphql(qd,{'id':i}); d=r['data']['disease'] if r.get('data') else None
    if d and d['drugAndClinicalCandidates']:
        dr=[]
        for x in d['drugAndClinicalCandidates']['rows']:
            for m in (x['drug'].get('mechanismsOfAction') or {}).get('rows') or []:
                for t in m['targets'] or []: dr.append({'drug':x['drug']['name'],'type':x['drug']['drugType'],'stage':x['maxClinicalStage'],'action':m['actionType'],'gene_id':t['id'],'symbol':t['approvedSymbol']})
        OT['drugs'][k]=pd.DataFrame(dr); print('   drugs count',d['drugAndClinicalCandidates']['count'],'rows',len(d['drugAndClinicalCandidates']['rows']),'| stages:',dict(collections.Counter(x['maxClinicalStage'] for x in d['drugAndClinicalCandidates']['rows'])),'| drug-target rows',len(dr))
pickle.dump(OT,open(C+'ot.pkl','wb'))
print(OT['drugs']['MASH'].head(8).to_string() if 'MASH' in OT['drugs'] else '')
# candidates: tractability, constraint, any drugs
G=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0); ok=~G.composition_marker&~G.IEG_set
cand=list(G.index[ok&(G.A_nas_robust|G.A_fib_robust)]); print('candidates to annotate',len(cand))
qt='query($ids:[String!]!){ targets(ensemblIds:$ids){ id approvedSymbol tractability{ modality label value } geneticConstraint{ constraintType oeUpper } drugAndClinicalCandidates{ count rows{ maxClinicalStage drug{ name } diseases{ name } } } } }'
TR=[]
for j in range(0,len(cand),40):
    r=open_targets_graphql(qt,{'ids':cand[j:j+40]})
    if r.get('errors'): print('ERR',str(r['errors'])[:400]); break
    for t in r['data']['targets']:
        tr={(x['modality'],x['label']) for x in t['tractability'] or [] if x['value']}; lof=[c['oeUpper'] for c in t['geneticConstraint'] or [] if c['constraintType']=='lof']
        dr=(t['drugAndClinicalCandidates'] or {}).get('rows') or []
        TR.append({'gene_id':t['id'],'symbol':t['approvedSymbol'],'SM_approved_or_clinical':any(m=='SM' and l in ('Approved Drug','Advanced Clinical','Phase 1 Clinical') for m,l in tr),'SM_tractable':any(m=='SM' for m,l in tr),'SM_labels':';'.join(sorted(l for m,l in tr if m=='SM')),'AB_tractable':any(m=='AB' for m,l in tr),'AB_labels':';'.join(sorted(l for m,l in tr if m=='AB')),'other_modalities':';'.join(sorted({m for m,l in tr if m not in('SM','AB')})),'LOEUF':lof[0] if lof else np.nan,'n_drugs':len({x['drug']['name'] for x in dr}),'max_stage':';'.join(sorted({str(x['maxClinicalStage']) for x in dr})),'drugs':';'.join(sorted({x['drug']['name'] for x in dr})[:6]),'drug_indications':';'.join(sorted({d['name'] for x in dr for d in (x.get('diseases') or [])})[:5])})
TR=pd.DataFrame(TR); TR.to_csv(C+'ot_tractability.csv',index=False); print(len(TR)); print(TR.head(5).to_string())


# %% cell 33
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-chem-drug-research/skills/sci-chem-drug-research"
exec(open(SKILL_DIR + "/kernel.py").read())
import os, pickle, numpy as np, pandas as pd
from scipy import stats
C=os.environ['CS_WORKDIR']+'/.cache/'; OT=pickle.load(open(C+'ot.pkl','rb')); os.makedirs('block5',exist_ok=True)
G=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0); ok=~G.composition_marker&~G.IEG_set
cand=list(G.index[ok&(G.A_nas_robust|G.A_fib_robust)])
qt='query($ids:[String!]!){ targets(ensemblIds:$ids){ id approvedSymbol tractability{ modality label value } geneticConstraint{ constraintType oeUpper } drugAndClinicalCandidates{ count rows{ maxClinicalStage drug{ name } } } } }'
TR=[]
for j in range(0,len(cand),40):
    r=open_targets_graphql(qt,{'ids':cand[j:j+40]})
    if r.get('errors'): print('ERR',str(r['errors'])[:300]); break
    for t in r['data']['targets']:
        tr={(x['modality'],x['label']) for x in t['tractability'] or [] if x['value']}; lof=[c['oeUpper'] for c in t['geneticConstraint'] or [] if c['constraintType']=='lof']; dr=(t['drugAndClinicalCandidates'] or {}).get('rows') or []
        st=[str(x['maxClinicalStage']) for x in dr]; order=['APPROVAL','PHASE_3','PHASE_2_3','PHASE_2','PHASE_1_2','PHASE_1','EARLY_PHASE_1','PRECLINICAL','UNKNOWN']
        TR.append({'gene_id':t['id'],'SM':';'.join(sorted(l for m,l in tr if m=='SM')),'AB':';'.join(sorted(l for m,l in tr if m=='AB')),'LOEUF':lof[0] if lof else np.nan,'n_drugs_any_indication':len({x['drug']['name'] for x in dr}),'best_stage_any':next((o for o in order if o in st),''),'drugs_any':';'.join(sorted({x['drug']['name'] for x in dr})[:5])})
TR=pd.DataFrame(TR).set_index('gene_id'); print('tractability rows',len(TR))
A=OT['assoc']; gen={}
for k in ['MASLD','MASH','cirrhosis','liver_fat','ALT','fibrosis_measurement']:
    d=A[k].set_index('gene_id'); gen[k]=d['genetic_association'] if 'genetic_association' in d else pd.Series(dtype=float); G['OT_gen_'+k]=gen[k].reindex(G.index)
    print(k,'genes with genetic_association score: >0',int((gen[k]>0).sum()),'| >=0.3',int((gen[k]>=.3).sum()),'| >=0.5',int((gen[k]>=.5).sum()))
late=['APPROVAL','PHASE_3','PHASE_2_3','PHASE_2']
D=pd.concat([OT['drugs'][k].assign(disease=k) for k in ['MASLD','MASH','cirrhosis'] if len(OT['drugs'].get(k,[]))]); D.to_csv('block5/Table_E0_open_targets_drugs_targets.csv',index=False)
Dm=D[D.disease.isin(['MASLD','MASH'])&D.stage.isin(late)]; Dc=D[(D.disease=='cirrhosis')&D.stage.isin(late)]
sets={'genetic: MASLD/MASH/liver fat, score>=0.3':set(G.index[(G[['OT_gen_MASLD','OT_gen_MASH','OT_gen_liver_fat']].max(axis=1)>=.3)]),'genetic: ALT, score>=0.5':set(G.index[G.OT_gen_ALT>=.5]),'genetic: cirrhosis or fibrosis measurement, score>=0.3':set(G.index[G[['OT_gen_cirrhosis','OT_gen_fibrosis_measurement']].max(axis=1)>=.3]),
      'clinical: drug targets phase 2+ in MASLD/MASH':set(Dm.gene_id)&set(G.index),'clinical: drug targets phase 2+ in cirrhosis':set(Dc.gene_id)&set(G.index)}
rows=[]
for lab,s in sets.items():
    for ax in ['A_nas','A_fib','U_nas','U_fib']:
        sig=G[ax+'_q']<.05; a=int(sig.reindex(list(s)).sum()); b=len(s)-a; c=int(sig.sum())-a; d=len(G)-len(s)-c; o,p=stats.fisher_exact([[a,b],[c,d]],alternative='greater')
        rows.append({'reference set (Open Targets)':lab,'n in tested genes':len(s),'axis':ax,'hits FDR<0.05':a,'frac':round(a/max(len(s),1),2),'background':round(c/(c+d),3),'OR':round(o,1),'P':float('%.2g'%p)})
B=pd.DataFrame(rows); pd.set_option('display.width',250,'display.max_colwidth',60); print(B.to_string(index=False)); B.to_csv('block5/Table_E1_benchmark_open_targets.csv',index=False)
# ---- composition scores vs the two axes
S=pd.read_csv('block4/Table_D0_samples_scores.csv',index_col=0); cr=[]
for ct in ['Hepatocito','HSC','Colangiocito','Macrofago','Linfocito','Endotelio','ieg']:
    bs={'fib':[], 'nas':[]}
    for c,g in S.groupby('cohort'):
        X=np.column_stack([np.ones(len(g)),g.fib,g.nas]); y=g[ct].values; XtXi=np.linalg.inv(X.T@X); b=XtXi@X.T@y; r=y-X@b; se=np.sqrt((r**2).sum()/(len(y)-3)*np.diag(XtXi)); bs['fib'].append(b[1]/se[1]); bs['nas'].append(b[2]/se[2])
    cr.append({'score':ct,'fibrosis: Stouffer z':round(np.sum(bs['fib'])/np.sqrt(8),1),'fibrosis: cohorts same sign':int((np.sign(bs['fib'])==np.sign(np.sum(bs['fib']))).sum()),'activity: Stouffer z':round(np.sum(bs['nas'])/np.sqrt(8),1),'activity: cohorts same sign':int((np.sign(bs['nas'])==np.sign(np.sum(bs['nas']))).sum()),'fib z per cohort':' '.join(f'{x:.1f}' for x in bs['fib']),'nas z per cohort':' '.join(f'{x:.1f}' for x in bs['nas'])})
CR=pd.DataFrame(cr); print('\ncomposition scores ~ fibrosis + NAS (joint), 8 cohorts:'); print(CR.to_string(index=False)); CR.to_csv('block5/Table_E2_composition_vs_axes.csv',index=False)
# ---- tiered target table
T=G[ok&(G.A_nas_robust|G.A_fib_robust)].copy(); T=T.join(TR)
T['axis']=np.where(T.A_nas_robust&T.A_fib_robust,'both',np.where(T.A_nas_robust,'activity','fibrosis')); T['z']=np.where(T.axis=='fibrosis',T.A_fib_z,T.A_nas_z); T['direction']=np.where(T.z>0,'up','down')
dm=Dm.groupby('gene_id').apply(lambda x:'; '.join(sorted({f"{r.drug} ({r.action.lower()}, {r.stage})" for r in x.itertuples()})[:4])); dc=Dc.groupby('gene_id').apply(lambda x:'; '.join(sorted({f"{r.drug} ({r.action.lower()}, {r.stage})" for r in x.itertuples()})[:3]))
T['drugs_MASLD_MASH']=dm.reindex(T.index); T['drugs_cirrhosis']=dc.reindex(T.index)
T['genetic_liver']=T[['OT_gen_MASLD','OT_gen_MASH','OT_gen_liver_fat','OT_gen_cirrhosis','OT_gen_fibrosis_measurement']].max(axis=1); 
def tier(r):
    if isinstance(r.drugs_MASLD_MASH,str) or isinstance(r.drugs_cirrhosis,str): return '1 clinical in liver disease'
    if (r.genetic_liver>=.1) or (r.OT_gen_ALT>=.3): return '2 human genetics'
    if r.best_stage_any in ('APPROVAL','PHASE_3','PHASE_2_3','PHASE_2'): return '3 drug in other indication'
    if isinstance(r.SM,str) and r.SM or (isinstance(r.AB,str) and r.AB): return '4 tractable, no drug'
    return '5 other'
T['tier']=T.apply(tier,axis=1); print('\ntiers by axis:'); print(pd.crosstab(T.tier,[T.axis,T.direction]).to_string())
cols=['gene_name','axis','direction','z','lineage_max','tier','OT_gen_MASLD','OT_gen_MASH','OT_gen_liver_fat','OT_gen_ALT','OT_gen_cirrhosis','drugs_MASLD_MASH','drugs_cirrhosis','best_stage_any','drugs_any','SM','AB','LOEUF','A_nas_z','A_nas_same','A_fib_z','A_fib_same','U_nas_z','U_fib_z']
T=T.sort_values(['tier','z'],key=lambda s: s if s.name=='tier' else -s.abs()); T[cols].round(3).to_csv('block5/Table_E3_targets_tiered.csv')
for t in ['1 clinical in liver disease','2 human genetics','3 drug in other indication']:
    x=T[T.tier==t]; print(f'\n== {t} (n={len(x)})'); print(x[['gene_name','axis','direction','z','lineage_max','OT_gen_MASLD','OT_gen_MASH','OT_gen_ALT','drugs_MASLD_MASH','drugs_cirrhosis','best_stage_any','drugs_any']].head(45).round(2).to_string(index=False))


# %% cell 34
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-chem-drug-research/skills/sci-chem-drug-research"
exec(open(SKILL_DIR + "/kernel.py").read())
import os, pickle, numpy as np, pandas as pd
from scipy import stats
C=os.environ['CS_WORKDIR']+'/.cache/'; OT=pickle.load(open(C+'ot.pkl','rb')); os.makedirs('block5',exist_ok=True)
G=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0); ok=~G.composition_marker&~G.IEG_set
cand=list(G.index[ok&(G.A_nas_robust|G.A_fib_robust)])
if os.path.exists(C+'ot_tr.pkl'): TR=pd.read_pickle(C+'ot_tr.pkl')
else:
    qt='query($ids:[String!]!){ targets(ensemblIds:$ids){ id approvedSymbol tractability{ modality label value } geneticConstraint{ constraintType oeUpper } drugAndClinicalCandidates{ count rows{ maxClinicalStage drug{ name } } } } }'
    TR=[]; order=['APPROVAL','PHASE_3','PHASE_2_3','PHASE_2','PHASE_1_2','PHASE_1','EARLY_PHASE_1','PRECLINICAL','UNKNOWN']
    for j in range(0,len(cand),40):
        r=open_targets_graphql(qt,{'ids':cand[j:j+40]})
        for t in r['data']['targets']:
            tr={(x['modality'],x['label']) for x in t['tractability'] or [] if x['value']}; lof=[c['oeUpper'] for c in t['geneticConstraint'] or [] if c['constraintType']=='lof']; dr=(t['drugAndClinicalCandidates'] or {}).get('rows') or []; st=[str(x['maxClinicalStage']) for x in dr]
            TR.append({'gene_id':t['id'],'SM':';'.join(sorted(l for m,l in tr if m=='SM')),'AB':';'.join(sorted(l for m,l in tr if m=='AB')),'LOEUF':lof[0] if lof else np.nan,'n_drugs_any_indication':len({x['drug']['name'] for x in dr}),'best_stage_any':next((o for o in order if o in st),''),'drugs_any':';'.join(sorted({x['drug']['name'] for x in dr})[:5])})
    TR=pd.DataFrame(TR).drop_duplicates('gene_id').set_index('gene_id'); TR.to_pickle(C+'ot_tr.pkl')
A=OT['assoc']
for k in ['MASLD','MASH','cirrhosis','liver_fat','ALT','fibrosis_measurement']:
    d=A[k].drop_duplicates('gene_id').set_index('gene_id'); g=d['genetic_association'] if 'genetic_association' in d else pd.Series(dtype=float); G['OT_gen_'+k]=g.reindex(G.index)
    print(k,'retrieved',len(d),'| genetic score >0:',int((g>0).sum()),'| >=0.3:',int((g>=.3).sum()),'| >=0.5:',int((g>=.5).sum()))
late=['APPROVAL','PHASE_3','PHASE_2_3','PHASE_2']
D=pd.concat([OT['drugs'][k].assign(disease=k) for k in ['MASLD','MASH','cirrhosis'] if len(OT['drugs'].get(k,[]))]); D.to_csv('block5/Table_E0_open_targets_drugs_targets.csv',index=False)
Dm=D[D.disease.isin(['MASLD','MASH'])&D.stage.isin(late)]; Dc=D[(D.disease=='cirrhosis')&D.stage.isin(late)]
sets={'genetic: MASLD/MASH/liver fat, score>=0.3':set(G.index[(G[['OT_gen_MASLD','OT_gen_MASH','OT_gen_liver_fat']].max(axis=1)>=.3)]),'genetic: ALT, score>=0.5':set(G.index[G.OT_gen_ALT>=.5]),'genetic: cirrhosis or fibrosis measurement, score>=0.3':set(G.index[G[['OT_gen_cirrhosis','OT_gen_fibrosis_measurement']].max(axis=1)>=.3]),
      'clinical: drug targets phase 2+ in MASLD/MASH':set(Dm.gene_id)&set(G.index),'clinical: drug targets phase 2+ in cirrhosis':set(Dc.gene_id)&set(G.index)}
rows=[]
for lab,s in sets.items():
    for ax in ['A_nas','A_fib','U_nas','U_fib']:
        sig=G[ax+'_q']<.05; a=int(sig.reindex(list(s)).sum()); b=len(s)-a; c=int(sig.sum())-a; d=len(G)-len(s)-c; o,p=stats.fisher_exact([[a,b],[c,d]],alternative='greater')
        rows.append({'reference set (Open Targets)':lab,'n':len(s),'axis':ax,'hits':a,'frac':round(a/max(len(s),1),2),'background':round(c/(c+d),3),'OR':round(o,1),'P':float('%.2g'%p)})
B=pd.DataFrame(rows); pd.set_option('display.width',250,'display.max_colwidth',70); print(B.to_string(index=False)); B.to_csv('block5/Table_E1_benchmark_open_targets.csv',index=False)
S=pd.read_csv('block4/Table_D0_samples_scores.csv',index_col=0); cr=[]
for ct in ['Hepatocito','HSC','Colangiocito','Macrofago','Linfocito','Endotelio','ieg']:
    bs={'fib':[], 'nas':[]}
    for c,g in S.groupby('cohort'):
        X=np.column_stack([np.ones(len(g)),g.fib,g.nas]); y=g[ct].values; XtXi=np.linalg.inv(X.T@X); b=XtXi@X.T@y; r=y-X@b; se=np.sqrt((r**2).sum()/(len(y)-3)*np.diag(XtXi)); bs['fib'].append(b[1]/se[1]); bs['nas'].append(b[2]/se[2])
    f,n=np.array(bs['fib']),np.array(bs['nas']); cr.append({'score':ct,'fibrosis z':round(f.sum()/np.sqrt(8),1),'fib same sign':int((np.sign(f)==np.sign(f.sum())).sum()),'activity z':round(n.sum()/np.sqrt(8),1),'act same sign':int((np.sign(n)==np.sign(n.sum())).sum()),'fib z per cohort':' '.join(f'{x:.1f}' for x in f),'nas z per cohort':' '.join(f'{x:.1f}' for x in n)})
CR=pd.DataFrame(cr); print('\ncomposition scores ~ fibrosis + NAS (joint), 8 cohorts, Stouffer z:'); print(CR.to_string(index=False)); CR.to_csv('block5/Table_E2_composition_vs_axes.csv',index=False)
T=G[ok&(G.A_nas_robust|G.A_fib_robust)].copy(); T=T.join(TR)
T['axis']=np.where(T.A_nas_robust&T.A_fib_robust,'both',np.where(T.A_nas_robust,'activity','fibrosis')); T['z']=np.where(T.axis=='fibrosis',T.A_fib_z,T.A_nas_z); T['direction']=np.where(T.z>0,'up','down')
fmt=lambda x:'; '.join(sorted({f"{r.drug} ({r.action.lower()}, {r.stage})" for r in x.itertuples()})[:4])
dm=pd.Series({k:fmt(v) for k,v in Dm.groupby('gene_id')}); dc=pd.Series({k:fmt(v) for k,v in Dc.groupby('gene_id')})
T['drugs_MASLD_MASH']=dm.reindex(T.index); T['drugs_cirrhosis']=dc.reindex(T.index); T['genetic_liver']=T[['OT_gen_MASLD','OT_gen_MASH','OT_gen_liver_fat','OT_gen_cirrhosis','OT_gen_fibrosis_measurement']].max(axis=1)
def tier(r):
    if isinstance(r.drugs_MASLD_MASH,str) or isinstance(r.drugs_cirrhosis,str): return '1 clinical in liver disease'
    if (r.genetic_liver>=.1) or (r.OT_gen_ALT>=.3): return '2 human genetics'
    if r.best_stage_any in late: return '3 drug in other indication'
    if (isinstance(r.SM,str) and r.SM!='') or (isinstance(r.AB,str) and r.AB!=''): return '4 tractable, no drug'
    return '5 other'
T['tier']=T.apply(tier,axis=1); print('\ntiers by axis and direction:'); print(pd.crosstab(T.tier,[T.axis,T.direction]).to_string())
cols=['gene_name','axis','direction','z','lineage_max','tier','OT_gen_MASLD','OT_gen_MASH','OT_gen_liver_fat','OT_gen_ALT','OT_gen_cirrhosis','drugs_MASLD_MASH','drugs_cirrhosis','best_stage_any','drugs_any','SM','AB','LOEUF','A_nas_z','A_nas_same','A_fib_z','A_fib_same','U_nas_z','U_fib_z']
T['absz']=T.z.abs(); T=T.sort_values(['tier','absz'],ascending=[True,False]); T[cols].round(3).to_csv('block5/Table_E3_targets_tiered.csv')
for t in ['1 clinical in liver disease','2 human genetics','3 drug in other indication']:
    x=T[T.tier==t]; print(f'\n== {t} (n={len(x)})'); print(x[['gene_name','axis','direction','z','lineage_max','OT_gen_MASLD','OT_gen_MASH','OT_gen_ALT','drugs_MASLD_MASH','drugs_cirrhosis','best_stage_any','drugs_any']].head(40).round(2).to_string(index=False))
print('\nknown clinical targets (phase 2+ MASLD/MASH) tested but NOT on any axis:',sorted(set(G.gene_name.reindex(list(sets['clinical: drug targets phase 2+ in MASLD/MASH'])))-set(T.gene_name)-set(G.gene_name[(G.A_nas_q<.05)|(G.A_fib_q<.05)]))[:80])


# %% cell 35
import pandas as pd
T=pd.read_csv('block5/Table_E3_targets_tiered.csv',index_col=0); pd.set_option('display.width',250,'display.max_colwidth',75)
print(pd.crosstab(T.tier,[T.axis,T.direction]).to_string())
x=T[T.tier.str.startswith('1')]; print('\nTIER 1'); print(x[['gene_name','axis','direction','z','lineage_max','drugs_MASLD_MASH','drugs_cirrhosis']].round(1).to_string(index=False))
x=T[T.tier.str.startswith('2')]; print('\nTIER 2 n=',len(x)); print(x[['gene_name','axis','direction','z','lineage_max','OT_gen_MASLD','OT_gen_liver_fat','OT_gen_ALT','OT_gen_cirrhosis','best_stage_any','SM','LOEUF']].round(2).head(60).to_string(index=False))
x=T[T.tier.str.startswith('4')]; print('\nTIER 4 n=',len(x),'| top by |z|:',', '.join(f'{r.gene_name}({r.z:+.1f},{r.lineage_max[:4]})' for r in x.head(45).itertuples()))


# %% cell 36
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-chem-drug-research/skills/sci-chem-drug-research"
exec(open(SKILL_DIR + "/kernel.py").read())
import pandas as pd, numpy as np, collections, os, pickle
from scipy import stats
D=pd.read_csv('block5/Table_E0_open_targets_drugs_targets.csv'); print({g:sorted(set(D[D.symbol==g].drug))[:4] for g in ['DGAT2','FASN','KHK','THRB','ACACA','FGFR1','KLB','NR1H4','GLP1R','PPARA','SCD','HSD17B13','PNPLA3']})
q='query($s:String!){ search(queryString:$s, entityNames:["disease"], page:{index:0,size:8}){ hits{ id name } } }'
for s in ['fatty liver disease','NAFLD','steatotic liver disease','steatohepatitis']:
    r=open_targets_graphql(q,{'s':s}); print(s,'->',[(h['id'],h['name']) for h in r['data']['search']['hits']])
r=open_targets_graphql('query($id:String!){ disease(efoId:$id){ name parents{ id name } children{ id name } } }',{'id':'EFO_1001248'}); print(r['data'])
r=open_targets_graphql('query($id:String!){ disease(efoId:$id){ name parents{ id name } children{ id name } } }',{'id':'MONDO_0007027'}); print(r['data'])
