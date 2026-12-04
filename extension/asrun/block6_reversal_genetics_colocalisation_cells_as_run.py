"""Cells 37-52 of the recorded session (asrun/session_record.ipynb), verbatim and in the order they ran.
Not refactored and not re-run as a script: paths point to the scratch folder of the session and some cells call public services
through the session's own clients. Kept as the exact record of how those tables were produced; see extension/README.md."""


# %% cell 37
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-bio-omics-datasets/skills/sci-bio-omics-datasets"
exec(open(SKILL_DIR + "/kernel.py").read())
import pickle, os, collections
C=os.environ['CS_WORKDIR']+'/.cache/'
recs=geo_get_series(['GSE150026','GSE148849','GSE83452'])['records']; pickle.dump(recs,open(C+'geo_tx.pkl','wb'))
for r in recs:
    print('\n==',r['accession'],r['n_samples'],r['series_type'],r['platforms'],'PMID',r['pubmed_ids'],'|',r['title']); print('  rel:',[x for x in r['relations'] if 'Series' in x]); print('  design:',(r['overall_design'] or '')[:700].replace('\n',' '))
    tags=collections.defaultdict(collections.Counter)
    for s in r['samples']:
        for c in s['characteristics']: tags[c['tag']][c['value']]+=1
    for t,cn in tags.items(): print('  ',t,':',dict(cn.most_common(10)) if len(cn)<=12 else f'{len(cn)} values e.g. {list(cn)[:4]}')
    print('  titles:',[s['title'] for s in r['samples']][:8]); print('  src:',dict(collections.Counter(s['source_name'] for s in r['samples']).most_common(5)))
    print('  supp:',[u.split('/')[-1] for u in r['supplementary_files']['series']],'| sample supp e.g.:',[u.split('/')[-1] for v in list(r['supplementary_files']['samples'].values())[:1] for u in v])


# %% cell 38
import os, pickle, gzip, urllib.request, numpy as np, pandas as pd
from scipy import stats
C=os.environ['CS_WORKDIR']+'/.cache/'; os.makedirs(C+'tx',exist_ok=True); os.makedirs('block6',exist_ok=True)
R={r['accession']:r for r in pickle.load(open(C+'geo_tx.pkl','rb'))}
u=R['GSE150026']['supplementary_files']['series'][0]; fn=C+'tx/'+u.split('/')[-1]
if not os.path.exists(fn): urllib.request.urlretrieve(u,fn)
X=pd.read_csv(fn,sep='\t',index_col=0); print(X.shape, X.index[:3].tolist(), X.columns[:4].tolist()); print(X.iloc[:3,:4])
G=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0); Gn=G.drop_duplicates('gene_name').set_index('gene_name')
idx=pd.Index(X.index.astype(str))
if idx.str.startswith('ENSG').mean()>.5: X.index=idx.str.split('.').str[0]; X=X.groupby(level=0).sum(); X=X.loc[X.index.intersection(G.index)]; X.index=G.gene_name.reindex(X.index).values
X=X.select_dtypes('number'); X=X[~X.index.duplicated()]; X=X.loc[X.index.intersection(Gn.index)]
m=pd.DataFrame({s['title']:{c['tag']:c['value'] for c in s['characteristics']} for s in R['GSE150026']['samples']}).T; m=m.loc[[c for c in X.columns if c in m.index]]; X=X[m.index]
L=np.log2(X.clip(lower=0)+1); L=L[(X.median(axis=1)>=10)]
pre=m[m.timepoint=='1'].set_index('participant'); post=m[m.timepoint=='2'].set_index('participant'); ids=[p for p in pre.index if p in post.index]
pre_s={v:k for k,v in zip(m.index,m.participant) if m.loc[k,'timepoint']=='1'}; 
def col(p,t): return m.index[(m.participant==p)&(m.timepoint==t)][0]
Dl=pd.DataFrame({p:L[col(p,'2')]-L[col(p,'1')] for p in ids}); trt=pd.Series({p:m.loc[col(p,'1'),'treatment'] for p in ids}); print('pairs',len(ids),trt.value_counts().to_dict())
a=Dl.loc[:,trt=='TESAMORELIN']; b=Dl.loc[:,trt=='PLACEBO']; t,p=stats.ttest_ind(a,b,axis=1,equal_var=False)
TX=pd.DataFrame({'delta_tesamorelin':a.mean(axis=1),'delta_placebo':b.mean(axis=1),'t':t,'p':p},index=Dl.index); TX['z']=np.sign(TX.t)*stats.norm.isf(TX.p/2); TX.round(5).to_csv('block6/Table_F1_tesamorelin_vs_placebo_per_gene.csv')
ok=~Gn.composition_marker&~Gn.IEG_set
def report(TX,lab,zc='z'):
    j=pd.concat([TX[zc],Gn[['A_nas_z','A_fib_z','U_nas_z','U_fib_z']]],axis=1,join='inner').dropna(); out={'intervention':lab,'genes':len(j)}
    for ax in ['A_nas_z','A_fib_z','U_fib_z']: r,pp=stats.spearmanr(j[zc],j[ax]); out[f'rho vs {ax}']=round(r,3); out[f'P {ax}']=float('%.2g'%pp)
    for nm,mask in [('activity up',Gn.A_nas_robust&ok&(Gn.A_nas_z>0)),('activity down',Gn.A_nas_robust&ok&(Gn.A_nas_z<0)),('fibrosis up',Gn.A_fib_robust&ok&(Gn.A_fib_z>0)),('fibrosis down',Gn.A_fib_robust&ok&(Gn.A_fib_z<0))]:
        g=[x for x in Gn.index[mask] if x in j.index]; u=stats.mannwhitneyu(j.loc[g,zc],j[zc].drop(g)); out[f'{nm}: n']=len(g); out[f'{nm}: median z (others {j[zc].drop(g).median():.2f})']=round(j.loc[g,zc].median(),2); out[f'{nm}: frac z<0']=round((j.loc[g,zc]<0).mean(),2); out[f'{nm}: P']=float('%.2g'%u.pvalue)
    return out
r1=report(TX,'tesamorelin vs placebo, 12 months (GSE150026)'); [print(k,':',v) for k,v in r1.items()]
pickle.dump([r1],open(C+'tx/reports.pkl','wb'))
# per-subject distribution of an activity score (mean z of activity-up minus activity-down robust genes), pre and post
up=[x for x in Gn.index[Gn.A_nas_robust&ok&(Gn.A_nas_z>0)] if x in L.index]; dn=[x for x in Gn.index[Gn.A_nas_robust&ok&(Gn.A_nas_z<0)] if x in L.index]
Z=((L.T-L.mean(axis=1))/L.std(axis=1)).T; sc=Z.loc[up].mean()-Z.loc[dn].mean(); d=pd.Series({p:sc[col(p,'2')]-sc[col(p,'1')] for p in ids})
print('\nactivity score change per participant (post - pre):'); 
for g in ['TESAMORELIN','PLACEBO']: print(g,'n=%d'%(trt==g).sum(),np.round(np.sort(d[trt==g].values),2))
print('Mann-Whitney P = %.3g'%stats.mannwhitneyu(d[trt=='TESAMORELIN'],d[trt=='PLACEBO']).pvalue)
pd.DataFrame({'participant':ids,'treatment':trt.values,'activity_score_pre':[sc[col(p,'1')] for p in ids],'activity_score_post':[sc[col(p,'2')] for p in ids]}).round(4).to_csv('block6/Table_F2_tesamorelin_activity_score_per_participant.csv',index=False)
print('top genes down with tesamorelin among activity-up:',TX.loc[[g for g in up if g in TX.index]].sort_values('z').head(15).round(2)[['delta_tesamorelin','delta_placebo','z']].to_string())


# %% cell 39
import os, gzip, urllib.request, io, pandas as pd, numpy as np
C=os.environ['CS_WORKDIR']+'/.cache/tx/'
def get(u,fn):
    if not os.path.exists(fn) or os.path.getsize(fn)==0: urllib.request.urlretrieve(u,fn)
    return fn
try:
    f=get('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE83nnn/GSE83452/matrix/GSE83452_series_matrix.txt.gz',C+'GSE83452_series_matrix.txt.gz'); print('matrix MB',os.path.getsize(f)/1e6)
    lines=gzip.open(f,'rt').read().split('\n'); i0=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')][0]
    M=pd.read_csv(io.StringIO('\n'.join(lines[i0+1:-2])),sep='\t',index_col=0); print(M.shape, M.index[:5].tolist()); print(M.iloc[:3,:4]); M.to_pickle(C+'GSE83452_expr.pkl')
    meta={l.split('\t')[0]:l.rstrip().split('\t')[1:] for l in lines[:i0] if l.startswith('!Sample_title') or l.startswith('!Sample_geo_accession')}
    ch=[l.rstrip().split('\t')[1:] for l in lines[:i0] if l.startswith('!Sample_characteristics_ch1')]; print(len(ch),[c[0] for c in ch])
    md=pd.DataFrame({'title':[x.strip('"') for x in meta['!Sample_title']]},index=[x.strip('"') for x in meta['!Sample_geo_accession']])
    for c in ch:
        k=c[0].strip('"').split(':')[0]; md[k]=[x.strip('"').split(': ',1)[-1] for x in c]
    md.to_pickle(C+'GSE83452_meta.pkl'); print(md.head(10).to_string())
except Exception as e: print('matrix FAIL',str(e)[:300])
for u in ['https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL16nnn/GPL16686/annot/GPL16686.annot.gz','https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL16nnn/GPL16686/soft/GPL16686_family.soft.gz']:
    try:
        f=get(u,C+u.split('/')[-1]); print(u.split('/')[-1],'MB',os.path.getsize(f)/1e6)
        with gzip.open(f,'rt',errors='ignore') as h:
            n=0
            for l in h:
                if l.startswith('!platform_table_begin') or l.startswith('ID\t'): print(l[:200]); print(next(h)[:300]); print(next(h)[:300]); break
                n+=1
                if n>400000: break
    except Exception as e: print('FAIL',u.split('/')[-1],str(e)[:200])


# %% cell 40
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-bio-omics-datasets/skills/sci-bio-omics-datasets"
exec(open(SKILL_DIR + "/kernel.py").read())
import pickle, os, collections, pandas as pd
C=os.environ['CS_WORKDIR']+'/.cache/'
R={r['accession']:r for r in pickle.load(open(C+'geo_series.pkl','rb'))}; r=R['GSE193066']
for s in r['samples'][:6]+r['samples'][104:112]: print(s['accession'],s['title'],s['source_name'],[(c['tag'],c['value']) for c in s['characteristics']])
print(collections.Counter(len(s['title']) for s in r['samples']), [s['title'] for s in r['samples']][100:120])
t='(NAFLD[All Fields] OR NASH[All Fields] OR MASLD[All Fields] OR MASH[All Fields] OR steatohepatitis[All Fields] OR "fatty liver"[All Fields]) AND liver[All Fields] AND (paired[All Fields] OR "before and after"[All Fields] OR baseline[All Fields] OR treatment[All Fields] OR placebo[All Fields] OR "bariatric"[All Fields] OR "weight loss"[All Fields]) AND "Homo sapiens"[Organism] AND gse[ETYP] AND "expression profiling by high throughput sequencing"[DataSet Type]'
f=geo_search_series(t,retmax=400); print(f['count'],f['complete'],f['search_warnings'])
D=pd.DataFrame([{'acc':x['accession'],'n':x.get('n_samples'),'pdat':x.get('pdat'),'title':x.get('title'),'summary':(x.get('summary') or '')[:260]} for x in f['records']]); D.to_csv(C+'geo_interventions.csv',index=False)
txt=D.title+' '+D.summary; m=txt.str.contains(r'biops|patients|subjects|participants|individuals',case=False)&txt.str.contains(r'bariatric|surgery|weight loss|placebo|trial|treated with|treatment with|follow-up|paired|semaglutide|resmetirom|liraglutide|pioglitazone|vitamin E|obeticholic|lanifibranor|diet|exercise|sleeve|gastric',case=False)&~txt.str.contains(r'mouse|mice|organoid|cell line|HepG2|Huh7',case=False)
for _,x in D[m&(D.n>=12)].sort_values('n',ascending=False).iterrows(): print(x.acc,x.n,x.pdat[:4],'|',x.title[:100],'||',x.summary[:130].replace('\n',' '))


# %% cell 41
import os, pickle, gzip, urllib.request, numpy as np, pandas as pd
from scipy import stats
C=os.environ['CS_WORKDIR']+'/.cache/'; R={r['accession']:r for r in pickle.load(open(C+'geo_series.pkl','rb'))}; r=R['GSE193066']
u=[x for x in r['supplementary_files']['series'] if 'HUn164' in x][0]; fn=C+'geo/'+u.split('/')[-1]
if not os.path.exists(fn): urllib.request.urlretrieve(u,fn)
X=pd.read_csv(fn,sep='\t',skiprows=2); X.index=X.gene_id.str.split(';').str[1]; X=X.drop(columns=['gene_name','gene_id']); X=X.groupby(level=0).sum()
G=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0); X=X.loc[X.index.intersection(G.index)]
m=pd.DataFrame({s['title']:{c['tag']:c['value'] for c in s['characteristics']} for s in r['samples']}).T; m['pid']=[t.split('_')[0] for t in m.index]; m['fib']=m['fibrosis stage'].astype(float); m['nas']=m['nafld activity score'].astype(float)
print('columns in file',X.shape[1],'| matched',len(set(X.columns)&set(m.index)))
second=m[m.biopsy=='2nd biopsy']; pairs=[]
for t,row in second.iterrows():
    first=[c for c in m.index[(m.pid==row.pid)&(m.biopsy=='1st biopsy')] if c in X.columns]
    if first and t in X.columns: pairs.append((first[0],t))
print('pairs',len(pairs)); L=np.log2(X+1); L=L[X.median(axis=1)>=1]
D=pd.DataFrame({b:L[b]-L[a] for a,b in pairs}); dn=np.array([m.nas[b]-m.nas[a] for a,b in pairs]); df_=np.array([m.fib[b]-m.fib[a] for a,b in pairs])
print('dNAS distribution',dict(zip(*np.unique(dn,return_counts=True)))); print('dFib distribution',dict(zip(*np.unique(df_,return_counts=True)))); print('corr(dNAS,dFib) %.2f'%np.corrcoef(dn,df_)[0,1])
Xd=np.column_stack([np.ones(len(dn)),dn,df_]); XtXi=np.linalg.inv(Xd.T@Xd); B=XtXi@Xd.T@D.values.T; Rr=D.values.T-Xd@B; dof=len(dn)-3; se=np.sqrt((Rr**2).sum(0)[None,:]/dof*np.diag(XtXi)[:,None])
LG=pd.DataFrame({'gene_name':G.gene_name.reindex(D.index),'dNAS_beta':B[1],'dNAS_z':B[1]/se[1],'dFib_beta':B[2],'dFib_z':B[2]/se[2]},index=D.index); os.makedirs('block6',exist_ok=True); LG.round(5).to_csv('block6/Table_F3_longitudinal_GSE193066_per_gene.csv')
# cross-sectional axes excluding GSE193066 (Stouffer over the other 7 cohorts)
oth=[c for c in G.columns if c.startswith('A_nas_z_GSE') and 'GSE193066' not in c]; G['A_nas_z7']=G[oth].sum(axis=1,min_count=4)/np.sqrt(G[oth].notna().sum(axis=1)); oth=[c for c in G.columns if c.startswith('A_fib_z_GSE') and 'GSE193066' not in c]; G['A_fib_z7']=G[oth].sum(axis=1,min_count=4)/np.sqrt(G[oth].notna().sum(axis=1))
oth=[c for c in G.columns if c.startswith('U_fib_z_GSE') and 'GSE193066' not in c]; G['U_fib_z7']=G[oth].sum(axis=1,min_count=4)/np.sqrt(G[oth].notna().sum(axis=1)); oth=[c for c in G.columns if c.startswith('U_nas_z_GSE') and 'GSE193066' not in c]; G['U_nas_z7']=G[oth].sum(axis=1,min_count=4)/np.sqrt(G[oth].notna().sum(axis=1))
j=LG.join(G[['A_nas_z7','A_fib_z7','U_nas_z7','U_fib_z7','A_nas_robust','A_fib_robust','A_nas_z','A_fib_z','composition_marker','IEG_set']]).dropna(subset=['dNAS_z','A_nas_z7'])
print('\nSpearman, within-patient change vs cross-sectional axes from the other 7 cohorts (n genes %d):'%len(j))
for a in ['dNAS_z','dFib_z']:
    print(' ',a,' | '.join('%s rho=%.3f (P=%.1e)'%(b,*stats.spearmanr(j[a],j[b])) for b in ['A_nas_z7','U_nas_z7','A_fib_z7','U_fib_z7']))
ok=~j.composition_marker&~j.IEG_set
for nm,mask,sgn in [('activity up',j.A_nas_robust&ok&(j.A_nas_z>0),1),('activity down',j.A_nas_robust&ok&(j.A_nas_z<0),-1)]:
    g=j.index[mask]; print(f'{nm}: n={len(g)} | dNAS_z median {j.dNAS_z[g].median():.2f} (others {j.dNAS_z.drop(g).median():.2f}), concordant {((np.sign(j.dNAS_z[g])==sgn).mean()):.0%}, P={stats.mannwhitneyu(j.dNAS_z[g],j.dNAS_z.drop(g)).pvalue:.2g} | dFib_z median {j.dFib_z[g].median():.2f}, P={stats.mannwhitneyu(j.dFib_z[g],j.dFib_z.drop(g)).pvalue:.2g}')
key=['CES1','GPD1','PKLR','GPAM','DGAT2','FASN','PNPLA3','TM6SF2','GCKR','KHK','FGF21','CYP7A1','PLIN1','INHBE','GHR','DPP4','PPARA','MPC1','INSR','APOF','FGL1','SHBG','SOCS2','IGFBP2','THRB','LPL','STARD10','MTCH2','AHCY','OSMR']
print(LG.set_index('gene_name').reindex(key)[['dNAS_z','dFib_z']].join(G.drop_duplicates('gene_name').set_index('gene_name')[['A_nas_z','A_fib_z']]).round(2).T.to_string())
G[['gene_name','A_nas_z7','A_fib_z7','U_nas_z7','U_fib_z7']].to_pickle(C+'axes7.pkl')


# %% cell 42
import os, sys, pickle, numpy as np, pandas as pd
from scipy import stats
C=os.environ['CS_WORKDIR']+'/.cache/'; sys.path.insert(0,C+'ls-run/scripts'); from common import MARKERS
R={r['accession']:r for r in pickle.load(open(C+'geo_tx.pkl','rb'))}
X=pd.read_csv(C+'tx/GSE150026_normalizedReadCounts.txt.gz',sep='\t',index_col=0); G=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0)
X=X.loc[X.index.intersection(G.index)]; m=pd.DataFrame({s['title']:{c['tag']:c['value'] for c in s['characteristics']} for s in R['GSE150026']['samples']}).T; X=X[[c for c in X.columns if c in m.index]]
L=np.log2(X+1); L=L[X.median(axis=1)>=10]; names=G.gene_name.reindex(L.index).astype(str); Z=((L.T-L.mean(axis=1))/L.std(axis=1)).T
comp=pd.DataFrame({ct:Z[names.str.match(p).values].mean() for ct,p in MARKERS.items()})
def col(p,t): return m.index[(m.participant==p)&(m.timepoint==t)][0]
ids=sorted(set(m.participant)); trt=np.array([1.0 if m.loc[col(p,'1'),'treatment']=='TESAMORELIN' else 0.0 for p in ids])
D=np.column_stack([L[col(p,'2')].values-L[col(p,'1')].values for p in ids]).T; dC=np.array([comp.loc[col(p,'2')].values-comp.loc[col(p,'1')].values for p in ids])
print('change in composition scores, tesamorelin minus placebo (t, P):')
for j,ct in enumerate(comp.columns): t,p=stats.ttest_ind(dC[trt==1,j],dC[trt==0,j]); print('  %-12s t=%.2f P=%.3f'%(ct,t,p))
def fit(Xd):
    XtXi=np.linalg.pinv(Xd.T@Xd); B=XtXi@Xd.T@D; Rr=D-Xd@B; dof=D.shape[0]-np.linalg.matrix_rank(Xd); se=np.sqrt((Rr**2).sum(0)/dof*XtXi[1,1]); return B[1]/se
z0=fit(np.column_stack([np.ones(len(ids)),trt])); z1=fit(np.column_stack([np.ones(len(ids)),trt,dC]))
T=pd.DataFrame({'gene_name':names.values,'z_unadj':z0,'z_comp_adj':z1},index=L.index).join(G[['A_nas_z','A_fib_z','U_nas_z','U_fib_z','A_nas_robust','composition_marker','IEG_set']])
T.round(4).to_csv('block6/Table_F1_tesamorelin_vs_placebo_per_gene.csv')
for zc in ['z_unadj','z_comp_adj']:
    j=T.dropna(subset=[zc,'A_nas_z']); print(zc,' | '.join('%s rho=%.3f (P=%.1e)'%(b,*stats.spearmanr(j[zc],j[b])) for b in ['A_nas_z','U_nas_z','A_fib_z','U_fib_z']))
    ok=~j.composition_marker&~j.IEG_set
    for nm,mask in [('activity up',j.A_nas_robust&ok&(j.A_nas_z>0)),('activity down',j.A_nas_robust&ok&(j.A_nas_z<0))]:
        g=j.index[mask]; print('   %s n=%d median z %.2f (others %.2f) frac<0 %.2f P=%.2g'%(nm,len(g),j.loc[g,zc].median(),j[zc].drop(g).median(),(j.loc[g,zc]<0).mean(),stats.mannwhitneyu(j.loc[g,zc],j[zc].drop(g)).pvalue))
key=['GHR','IGF1','IGFBP2','SOCS2','CES1','GPD1','PKLR','GPAM','DGAT2','FASN','PNPLA3','CYP7A1','PLIN1','INHBE','DPP4','PPARA','MPC1','APOF','FGL1','SHBG','THRB']
print(T.set_index('gene_name').reindex(key)[['z_unadj','z_comp_adj','A_nas_z']].round(2).T.to_string())


# %% cell 43
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-chem-drug-research/skills/sci-chem-drug-research"
exec(open(SKILL_DIR + "/kernel.py").read())
import json
q='''query($d:String!,$g:[String!]!){ disease(efoId:$d){ evidences(ensemblIds:$g, datasourceIds:["gene_burden","gwas_credible_sets"], size:20){ count rows{ datasourceId score variantEffect directionOnTrait beta oddsRatio target{approvedSymbol} studyId
   credibleSet{ studyLocusId beta pValueMantissa pValueExponent variant{ id rsIds } study{ traitFromSource projectId } } } } } }'''
r=open_targets_graphql(q,{'d':'OBA_2050062','g':['ENSG00000100344','ENSG00000119927']}); print(str(r.get('errors'))[:1500]); print(json.dumps(r.get('data'))[:2500])


# %% cell 44
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-chem-drug-research/skills/sci-chem-drug-research"
exec(open(SKILL_DIR + "/kernel.py").read())
for t in ['Evidence','CredibleSet','Colocalisation','Study','Biosample']:
    r=open_targets_graphql('query($t:String!){ __type(name:$t){ fields{ name args{ name } type{ name kind ofType{ name } } } } }',{'t':t})
    f=(r.get('data') or {}).get('__type'); print('\n',t,':', ', '.join(x['name']+('('+','.join(a['name'] for a in x['args'])+')' if x['args'] else '') for x in f['fields']) if f else r.get('errors'))


# %% cell 45
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-chem-drug-research/skills/sci-chem-drug-research"
exec(open(SKILL_DIR + "/kernel.py").read())
import os, pickle, json, numpy as np, pandas as pd
C=os.environ['CS_WORKDIR']+'/.cache/'; T=pd.read_csv('block5/Table_E3_targets_tiered.csv',index_col=0)
G=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0)
extra=['PNPLA3','TM6SF2','GCKR','GPAM','HSD17B13','MTARC1','PPP1R3B','DGAT2','FASN','KHK','FGF21','PPARA','MPC1','INSR','CES1','GPD1','PLIN1','INHBE','INHBC','APOF','FGL1','SOCS2','GHR','DPP4','OSMR','MME','AKR1D1','CYP7A1','THRB','SHBG']
genes=list(dict.fromkeys(list(T.index[T.tier.str.startswith('2')])+list(G.index[G.gene_name.isin(extra)]))); print('genes',len(genes))
DIS={'ALT':'OBA_2050062','MASLD':'EFO_1001248','liver fat':'EFO_0010821'}
q='''query($d:String!,$g:[String!]!){ disease(efoId:$d){ evidences(ensemblIds:$g, datasourceIds:["gene_burden","gwas_credible_sets"], size:60){ count rows{ datasourceId score beta oddsRatio directionOnTrait directionOnTarget statisticalMethod
  variantFunctionalConsequence{ label } target{ id approvedSymbol }
  credibleSet{ studyLocusId beta pValueExponent variant{ id rsIds } study{ traitFromSource nSamples }
    colocalisation(studyTypes:[eqtl], page:{index:0,size:60}){ rows{ h4 clpp betaRatioSignAverage colocalisationMethod otherStudyLocus{ qtlGeneId study{ projectId biosample{ biosampleName } } } } } } } } } }'''
if os.path.exists(C+'ot_dir.pkl'): rows=pickle.load(open(C+'ot_dir.pkl','rb'))
else:
    rows=[]; err=0
    for g in genes:
        for dn,d in DIS.items():
            r=open_targets_graphql(q,{'d':d,'g':[g]})
            if r.get('errors') or not (r.get('data') or {}).get('disease'):
                err+=1
                if err<3: print('ERR',g,dn,str(r.get('errors'))[:300])
                continue
            for e in r['data']['disease']['evidences']['rows']:
                cs=e.get('credibleSet') or {}; base={'gene_id':g,'symbol':e['target']['approvedSymbol'],'trait_group':dn,'source':e['datasourceId'],'score':e['score'],'beta':e.get('beta') if e.get('beta') is not None else cs.get('beta'),'OR':e.get('oddsRatio'),'directionOnTrait':e.get('directionOnTrait'),'directionOnTarget':e.get('directionOnTarget'),'consequence':(e.get('variantFunctionalConsequence') or {}).get('label'),'method':e.get('statisticalMethod'),'trait':(cs.get('study') or {}).get('traitFromSource'),'variant':(cs.get('variant') or {}).get('id'),'studyLocusId':cs.get('studyLocusId')}
                co=((cs.get('colocalisation') or {}).get('rows')) or []
                own=[c for c in co if (c.get('otherStudyLocus') or {}).get('qtlGeneId')==g]
                if not own: rows.append({**base})
                for c in own:
                    st=(c['otherStudyLocus'].get('study') or {}); rows.append({**base,'eqtl_tissue':((st.get('biosample') or {}).get('biosampleName')),'eqtl_project':st.get('projectId'),'h4':c.get('h4'),'clpp':c.get('clpp'),'betaRatioSign':c.get('betaRatioSignAverage'),'coloc_method':c.get('colocalisationMethod')})
    pickle.dump(rows,open(C+'ot_dir.pkl','wb')); print('errors',err)
E=pd.DataFrame(rows); print(E.shape, E.source.value_counts().to_dict()); print(E.directionOnTrait.value_counts(dropna=False).to_dict(), E.directionOnTarget.value_counts(dropna=False).to_dict())
os.makedirs('block6',exist_ok=True); E.to_csv('block6/Table_F4_genetic_direction_evidence.csv',index=False)
print(E[E.source=='gene_burden'][['symbol','trait_group','score','beta','OR','directionOnTrait','directionOnTarget','consequence','method']].drop_duplicates().head(40).to_string(index=False))
if 'h4' in E:
    co=E[E.h4.notna()|E.clpp.notna()].copy(); print('\ncoloc rows with own-gene eQTL:',len(co),'| genes:',co.symbol.nunique(),'| tissues:',co.eqtl_tissue.value_counts().head(12).to_dict())


# %% cell 46
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-chem-drug-research/skills/sci-chem-drug-research"
exec(open(SKILL_DIR + "/kernel.py").read())
import os, pickle, pandas as pd, numpy as np, collections
C=os.environ['CS_WORKDIR']+'/.cache/'; E=pd.read_csv('block6/Table_F4_genetic_direction_evidence.csv'); G=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0)
cs=E[(E.source=='gwas_credible_sets')&E.studyLocusId.notna()].sort_values('score',ascending=False).drop_duplicates(['gene_id','studyLocusId']); top=cs.groupby('gene_id').head(4); print('credible sets to check',len(top),'genes',top.gene_id.nunique())
q='query($id:String!){ credibleSet(studyLocusId:$id){ studyLocusId beta colocalisation(studyTypes:[eqtl,pqtl], page:{index:0,size:200}){ count rows{ h4 clpp betaRatioSignAverage rightStudyType otherStudyLocus{ qtlGeneId study{ projectId studyType biosample{ biosampleName } } } } } } }'
rows=[]; n=0
for r in top.itertuples():
    a=open_targets_graphql(q,{'id':r.studyLocusId})
    if a.get('errors') or not (a.get('data') or {}).get('credibleSet'):
        n+=1
        if n<3: print('ERR',str(a.get('errors'))[:300])
        continue
    co=a['data']['credibleSet']['colocalisation'] or {}
    for c in co.get('rows') or []:
        o=c.get('otherStudyLocus') or {}; st=o.get('study') or {}
        rows.append({'gene_id':r.gene_id,'symbol':r.symbol,'trait_group':r.trait_group,'trait':r.trait,'gwas_beta':r.beta,'variant':r.variant,'studyLocusId':r.studyLocusId,'qtl_gene':o.get('qtlGeneId'),'qtl_type':c.get('rightStudyType'),'tissue':(st.get('biosample') or {}).get('biosampleName'),'project':st.get('projectId'),'h4':c.get('h4'),'clpp':c.get('clpp'),'betaRatioSign':c.get('betaRatioSignAverage')})
K=pd.DataFrame(rows); pickle.dump(K,open(C+'ot_coloc.pkl','wb')); print('coloc rows',len(K),'errors',n)
if len(K):
    K['own']=K.gene_id==K.qtl_gene; print('own-gene rows',int(K.own.sum()),'| genes with own-gene QTL coloc',K[K.own].symbol.nunique()); print(K[K.own].tissue.value_counts().head(15).to_dict())
    K.to_csv('block6/Table_F5_coloc_GWAS_QTL.csv',index=False)
    O=K[K.own&((K.h4.fillna(0)>=0.8)|(K.clpp.fillna(0)>=0.01))].copy(); O['liver']=O.tissue.fillna('').str.contains('liver|hepat',case=False)
    S=O.groupby(['symbol','trait_group']).apply(lambda d: pd.Series({'n_coloc':len(d),'n_tissues':d.tissue.nunique(),'liver_coloc':int(d.liver.sum()),'frac_sign_positive':round((d.betaRatioSign>0).mean(),2),'mean_sign':round(d.betaRatioSign.mean(),2),'liver_sign':round(d[d.liver].betaRatioSign.mean(),2) if d.liver.any() else np.nan,'max_h4':round(d.h4.max(),2) if d.h4.notna().any() else np.nan})).reset_index()
    Gn=G.set_index('gene_name'); S['A_nas_z']=Gn.A_nas_z.reindex(S.symbol).values.round(1); S['A_fib_z']=Gn.A_fib_z.reindex(S.symbol).values.round(1)
    pd.set_option('display.width',250); print(S.to_string(index=False)); S.to_csv('block6/Table_F6_direction_summary.csv',index=False)


# %% cell 47
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-chem-drug-research/skills/sci-chem-drug-research"
exec(open(SKILL_DIR + "/kernel.py").read())
import os, pickle, pandas as pd, numpy as np
C=os.environ['CS_WORKDIR']+'/.cache/'; E=pd.read_csv('block6/Table_F4_genetic_direction_evidence.csv'); G=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0)
cs=E[(E.source=='gwas_credible_sets')&E.studyLocusId.notna()].sort_values('score',ascending=False).drop_duplicates(['gene_id','studyLocusId']); top=cs.groupby('gene_id').head(4)
q='query($id:String!){ credibleSet(studyLocusId:$id){ colocalisation(studyTypes:[eqtl,pqtl], page:{index:0,size:300}){ rows{ h4 clpp betaRatioSignAverage rightStudyType otherStudyLocus{ study{ projectId target{ id approvedSymbol } biosample{ biosampleName } } } } } } }'
rows=[]; n=0
for r in top.itertuples():
    a=open_targets_graphql(q,{'id':r.studyLocusId})
    if a.get('errors') or not (a.get('data') or {}).get('credibleSet'):
        n+=1
        if n<3: print('ERR',str(a.get('errors'))[:300])
        continue
    for c in (a['data']['credibleSet']['colocalisation'] or {}).get('rows') or []:
        st=(c.get('otherStudyLocus') or {}).get('study') or {}; tg=st.get('target') or {}
        rows.append({'gene_id':r.gene_id,'symbol':r.symbol,'trait_group':r.trait_group,'trait':r.trait,'gwas_beta':r.beta,'variant':r.variant,'studyLocusId':r.studyLocusId,'qtl_gene':tg.get('id'),'qtl_symbol':tg.get('approvedSymbol'),'qtl_type':c.get('rightStudyType'),'tissue':(st.get('biosample') or {}).get('biosampleName'),'project':st.get('projectId'),'h4':c.get('h4'),'clpp':c.get('clpp'),'betaRatioSign':c.get('betaRatioSignAverage')})
K=pd.DataFrame(rows); K['own']=K.gene_id==K.qtl_gene; K.to_csv('block6/Table_F5_coloc_GWAS_QTL.csv',index=False); print('rows',len(K),'err',n,'| own-gene',int(K.own.sum()),'genes',K[K.own].symbol.nunique(),'| qtl types',K[K.own].qtl_type.value_counts().to_dict()); print('tissues (own):',K[K.own].tissue.value_counts().head(12).to_dict())
O=K[K.own&((K.h4.fillna(0)>=0.8)|(K.clpp.fillna(0)>=0.01))].copy(); O['liver']=O.tissue.fillna('').str.contains('liver|hepat',case=False)
# effect of higher expression on trait = sign(betaRatio): +1 means the allele raising expression raises the trait
def summ(d):
    l=d[d.liver]; return pd.Series({'coloc':len(d),'tissues':d.tissue.nunique(),'pos':int((d.betaRatioSign>0).sum()),'neg':int((d.betaRatioSign<0).sum()),'liver coloc':len(l),'liver pos':int((l.betaRatioSign>0).sum()),'liver neg':int((l.betaRatioSign<0).sum())})
S=O.groupby(['symbol','trait_group','qtl_type']).apply(summ).reset_index(); Gn=G.drop_duplicates('gene_name').set_index('gene_name')
S['A_nas_z']=Gn.A_nas_z.reindex(S.symbol).values.round(1); S['A_fib_z']=Gn.A_fib_z.reindex(S.symbol).values.round(1)
S['higher expression -> trait']=np.where(S.pos>2*S.neg,'raises',np.where(S.neg>2*S.pos,'lowers','mixed'))
S['expression in disease']=np.where(S.A_nas_z.abs()>=S.A_fib_z.abs(),np.where(S.A_nas_z>0,'up (activity)','down (activity)'),np.where(S.A_fib_z>0,'up (fibrosis)','down (fibrosis)'))
S['reading']=[('causal-concordant: inhibit' if (h=='raises' and 'up' in e) else 'causal-concordant: restore/activate' if (h=='lowers' and 'down' in e) else 'compensatory: up but protective' if (h=='lowers' and 'up' in e) else 'compensatory: down but harmful when high' if (h=='raises' and 'down' in e) else 'unclear') for h,e in zip(S['higher expression -> trait'],S['expression in disease'])]
pd.set_option('display.width',260,'display.max_rows',200); print(S.sort_values(['reading','symbol']).to_string(index=False)); S.to_csv('block6/Table_F6_direction_summary.csv',index=False)
print('\nreading counts (gene-trait-QTL type rows):',S.reading.value_counts().to_dict()); print('genes per reading:',S.groupby('reading').symbol.unique().apply(lambda x:', '.join(sorted(x))).to_dict())


# %% cell 48
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-bio-omics-datasets/skills/sci-bio-omics-datasets"
exec(open(SKILL_DIR + "/kernel.py").read())
import os, pickle, json, collections
C=os.environ['CS_WORKDIR']+'/.cache/'
import inspect; print(inspect.signature(geo_get_series), inspect.signature(geo_search_series))
r=geo_get_series(['GSE115469','GSE151648','GSE320593','GSE136103'])
print(type(r), list(r.keys()) if isinstance(r,dict) else '')
S=r.get('series') or r.get('results') or r
pickle.dump(r,open(C+'geo_b7.pkl','wb'))
for s in (S if isinstance(S,list) else S.values()):
    print('\n',s.get('accession'),'|',s.get('title'),'| n',len(s.get('samples',[])),'|',[k for k in s.keys()])
    print('  supp:',s.get('supplementary_files') or s.get('supplementary'))
    ch=collections.Counter((c['tag'],c['value']) for x in s.get('samples',[]) for c in x['characteristics'])
    tags=collections.Counter(c['tag'] for x in s.get('samples',[]) for c in x['characteristics']); print('  tags:',dict(tags))
    print('  ex:',[(x['title'],[(c['tag'],c['value']) for c in x['characteristics']]) for x in s.get('samples',[])[:3]])
REC={x['accession']:x for x in pickle.load(open(C+'geo_series.pkl','rb'))}
for a in ['GSE162694','GSE276114','GSE135251','GSE130970']:
    if a in REC:
        tags=collections.defaultdict(collections.Counter)
        for x in REC[a]['samples']:
            for c in x['characteristics']: tags[c['tag']][c['value']]+=1
        print('\n',a,{t:(dict(v) if len(v)<8 else len(v)) for t,v in tags.items()})
for q in ['SomaScan NAFLD','proteomics liver biopsy NASH fibrosis','liver ischemia reperfusion transplant biopsy RNA-seq human','surgical stress liver biopsy laparoscopy percutaneous']:
    try:
        a=geo_search_series(q+' AND Homo sapiens[Organism]'); L=a.get('series') or a.get('results') or []
        print('\n##',q,a.get('count'));
        for x in L[:12]: print('  ',x.get('accession'),'|',(x.get('title') or '')[:110],'| n',x.get('n_samples'),'|',x.get('type') or x.get('gds_type'))
    except Exception as e: print('ERR',q,str(e)[:200])


# %% cell 49
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-bio-omics-datasets/skills/sci-bio-omics-datasets"
exec(open(SKILL_DIR + "/kernel.py").read())
import os, pickle, json, collections
C=os.environ['CS_WORKDIR']+'/.cache/'
r=geo_get_series(['GSE115469','GSE151648','GSE320593','GSE136103']); pickle.dump(r,open(C+'geo_b7.pkl','wb'))
for s in r['records']:
    print('\n',s.get('accession'),'|',s.get('title'),'| n',len(s.get('samples',[])),'|',list(s.keys()))
    print('  supp:',[v for k,v in s.items() if 'supp' in k.lower()])
    tags=collections.defaultdict(collections.Counter)
    for x in s.get('samples',[]):
        for c in x['characteristics']: tags[c['tag']][c['value']]+=1
    print('  tags:',{t:(dict(v) if len(v)<8 else len(v)) for t,v in tags.items()}); print('  titles:',[x['title'] for x in s.get('samples',[])[:6]])
REC={x['accession']:x for x in pickle.load(open(C+'geo_series.pkl','rb'))}
for a in ['GSE162694','GSE276114','GSE135251','GSE130970']:
    if a in REC:
        tags=collections.defaultdict(collections.Counter)
        for x in REC[a]['samples']:
            for c in x['characteristics']: tags[c['tag']][c['value']]+=1
        print('\n',a,{t:(dict(v) if len(v)<8 else len(v)) for t,v in tags.items()})
for q in ['SomaScan NAFLD','proteomics liver biopsy NASH fibrosis','liver ischemia reperfusion transplant biopsy RNA-seq','liver biopsy surgical percutaneous sampling method expression']:
    try:
        a=geo_search_series(q+' AND Homo sapiens[Organism]',retmax=15); print('\n##',q,{k:(v if not isinstance(v,list) else len(v)) for k,v in a.items()})
        L=[v for v in a.values() if isinstance(v,list)][0]
        for x in L[:15]: print('  ',json.dumps(x)[:230])
    except Exception as e: print('ERR',q,str(e)[:300])


# %% cell 50
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-bio-omics-datasets/skills/sci-bio-omics-datasets"
exec(open(SKILL_DIR + "/kernel.py").read())
import os, pickle, json, collections, urllib.request
C=os.environ['CS_WORKDIR']+'/.cache/'; D=C+'b7/'; os.makedirs(D,exist_ok=True)
r=pickle.load(open(C+'geo_b7.pkl','rb')); R={s['accession']:s for s in r['records']}
r2=geo_get_series(['GSE251855','GSE162694']); 
for s in r2['records']: R[s['accession']]=s
pickle.dump(R,open(C+'geo_b7.pkl','wb'))
for a in ['GSE151648','GSE320593','GSE251855','GSE162694']:
    s=R[a]; print('\n',a,'|',s['title'],'| n',len(s['samples']),'|',s.get('series_type'),'| pubmed',s.get('pubmed_ids')); print('  design:',(s.get('overall_design') or '')[:700]); print('  supp:',s['supplementary_files'].get('series'))
    tags=collections.defaultdict(collections.Counter)
    for x in s['samples']:
        for c in x['characteristics']: tags[c['tag']][c['value']]+=1
    print('  tags:',{t:(dict(v) if len(v)<9 else len(v)) for t,v in tags.items()})
    print('  titles:',[x['title'] for x in s['samples'] if a!='GSE320593' or 'liver' in x['title']][:8]); print('  sample keys:',list(s['samples'][0].keys()))
urls=R['GSE115469']['supplementary_files']['series']+R['GSE151648']['supplementary_files']['series']+[u for u in R['GSE320593']['supplementary_files']['series'] if 'liver' in u]+R['GSE251855']['supplementary_files']['series']
for u in urls:
    f=D+u.split('/')[-1]
    if not os.path.exists(f):
        try: urllib.request.urlretrieve(u,f)
        except Exception as e: print('ERR',u,str(e)[:200]); continue
    print(f.split('/')[-1],os.path.getsize(f))


# %% cell 51
import os, pandas as pd, numpy as np, gzip
D=os.environ['CS_WORKDIR']+'/.cache/b7/'
ct=pd.read_csv(D+'GSE115469_CellClusterType.txt.gz',sep='\t'); print(ct.shape); print(ct.head()); print(ct.iloc[:,-1].value_counts().to_dict()); print(ct.iloc[:,1].value_counts().to_dict() if ct.shape[1]>2 else '')
with gzip.open(D+'GSE115469_Data.csv.gz','rt') as f:
    h=f.readline().split(','); print(len(h),h[:4]); l=f.readline().split(','); print(l[:8])
X=pd.read_csv(D+'GSE115469_Data.csv.gz',index_col=0); print(X.shape, float(X.values.max()), float(X.iloc[:,0].sum()), float(np.expm1(X.iloc[:,0]).sum()), float((2**X.iloc[:,0]-1).sum())); X.to_pickle(D+'macparland.pkl')
for f,sep in [('GSE151648_liver-iri-counts.txt.gz','\t'),('GSE320593_liver.counts.csv.gz',',')]:
    t=pd.read_csv(D+f,sep=sep,nrows=5); print(f,t.shape); print(t.iloc[:,:6])
    print(list(t.columns[:12]))
x=pd.ExcelFile(D+'GSE251855_NASH_SomScan_1-3k_57_samples_v2.xlsx'); print(x.sheet_names)
for s in x.sheet_names:
    t=x.parse(s,header=None); print(s,t.shape); print(t.iloc[:12,:8].to_string())


# %% cell 52
import os, pandas as pd, numpy as np
D=os.environ['CS_WORKDIR']+'/.cache/b7/'; R=pd.read_pickle(D+'macparland.pkl'); ct=pd.read_csv(D+'GSE115469_CellClusterType.txt.gz',sep='\t').set_index('CellName')
h=ct.index[ct.CellType=='Hepatocyte_1'][:300]; v=R.loc['ALB',h]; print('ALB hep q',np.quantile(v,[0,.1,.5,.9,1]).round(2)); t=ct.index[ct.CellType=='alpha-beta_T_Cells'][:300]; print('ALB T q',np.quantile(R.loc['ALB',t],[0,.5,.9,1]).round(2))
x=R.iloc[:,:200].values; nz=x[x>0]; print('nonzero q',np.quantile(nz,[0,.01,.1,.5,.9,.99,1]).round(3)); print('min nonzero per cell (first 10)',[round(float(c[c>0].min()),3) for c in x.T[:10]]); print('sum per cell lin',x.sum(0)[:5].round(0),'2^x-1',(2**x-1).sum(0)[:5].round(0),'expm1',np.expm1(x).sum(0)[:5].round(0))
import sklearn; print(sklearn.__version__)
