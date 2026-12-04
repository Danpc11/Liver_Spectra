"""Cells 93-103 of the recorded session (asrun/session_record.ipynb), verbatim and in the order they ran.
Not refactored and not re-run as a script: paths point to the scratch folder of the session and some cells call public services
through the session's own clients. Kept as the exact record of how those tables were produced; see extension/README.md."""


# %% cell 93
import os,glob,pandas as pd,pickle
W=os.environ['CS_WORKDIR']
for b in ['block10','block8','block7']:
    print(b,[os.path.basename(f) for f in sorted(glob.glob(f'{W}/results/{b}/*'))])
for f in sorted(glob.glob(f'{W}/results/block10/Table_M*.csv')):
    d=pd.read_csv(f,nrows=3); print(os.path.basename(f),d.shape,list(d.columns)[:20])
m=pickle.load(open(f'{W}/.cache/ls-run/results/intermediate/meta.pkl','rb'))
print(type(m))
if isinstance(m,dict):
    for k,v in m.items(): print(k,v.shape,list(v.columns)[:25])
else: print(m.shape,list(m.columns))
print(os.listdir(f'{W}/.cache'))

# %% cell 94
import os,pandas as pd,numpy as np,pickle,warnings;warnings.filterwarnings('ignore')
W=os.environ['CS_WORKDIR']
src=open(f'{W}/results/block10/22_reference_deconvolution.py').read().split('# ---------- reference signature')[0]
print(src[:3500])

# %% cell 95
REC={r['accession']:r for r in pickle.load(open(f'{W}/.cache/geo_series.pkl','rb'))}
def meta(acc): return pd.DataFrame({s['title']:{c['tag'].strip().lower():c['value'] for c in s['characteristics']} for s in REC[acc]['samples']}).T
for a in ['GSE130970','GSE135251','GSE162694','GSE174478','GSE281797','GSE193066','GSE192959','GSE193080']:
    if a not in REC: print(a,'no rec'); continue
    m=meta(a); print(a,m.shape)
    for c in m.columns: print('   ',c,'|',m[c].nunique(),'|',list(m[c].dropna().unique()[:6]))
M1=pd.read_csv(f'{W}/results/block10/Table_M1_scores_per_sample_8_cohorts.csv'); print(M1.head(3)); print(M1.groupby(['cohort','stage']).size().unstack())
G2=pd.read_csv(f'{W}/results/block7/Table_G2_fractions_per_sample.csv'); print(G2.head(3).T)

# %% cell 96
import statsmodels.formula.api as smf
from scipy import stats
M=pd.read_pickle(f'{W}/.cache/ls-run/results/intermediate/meta.pkl')
G2=G2.rename(columns={'Unnamed: 0':'sample'})
D=M1.merge(G2[['sample','cohort','sexo','wNNLS_Hepatocyte','nuSVR_Hepatocyte','Hepatocito']],on=['sample','cohort'],how='left')
print('merge ok',D.wNNLS_Hepatocyte.notna().mean(), D.sexo.value_counts(dropna=False).to_dict())
# age
age={}
for s in M.index: age[s]=pd.to_numeric(M.loc[s,'edad'],errors='coerce')
for a,key in [('GSE174478',lambda t:t.split()[-1]),('GSE281797',None),('GSE193066',None),('GSE192959',None),('GSE193080',None)]:
    m=meta(a); col=[c for c in m.columns if c.startswith('age')][0]
    for t,v in m[col].items(): age[key(t) if key else t]=pd.to_numeric(v,errors='coerce')
D['age']=D['sample'].map(age); print(D.groupby('cohort').age.apply(lambda x:x.notna().mean()).round(2).to_dict())
D['sex']=D.sexo.astype(str).str[0].str.upper().map({'M':'M','F':'F'})
print(D.groupby('cohort').sex.value_counts().unstack())
D['pat']=D.stage>=0   # patients only (controls coded -1)
D.to_csv(f'{W}/.cache/openq_D.csv',index=False)
def dl(b,se):
    b=np.array(b);se=np.array(se);w=1/se**2;bf=(w*b).sum()/w.sum();Q=(w*(b-bf)**2).sum();k=len(b)
    t2=max(0,(Q-(k-1))/(w.sum()-(w**2).sum()/w.sum())) if k>1 else 0
    w=1/(se**2+t2);B=(w*b).sum()/w.sum();S=np.sqrt(1/w.sum());return B,S,2*stats.norm.sf(abs(B/S)),k
def meta_fit(f,term,d=D,minn=25):
    bs=[];ses=[];cs=[]
    for c,g in d.groupby('cohort'):
        g=g.dropna(subset=[v for v in ['A','C','stage','nas','wNNLS_Hepatocyte','sex','age'] if v in f])
        if len(g)<minn: continue
        try:
            r=smf.ols(f,g).fit()
            if term in r.params and np.isfinite(r.bse[term]) and r.bse[term]>0: bs.append(r.params[term]);ses.append(r.bse[term]);cs.append(c)
        except Exception as e: pass
    B,S,P,k=dl(bs,ses); return dict(model=f,term=term,beta=round(B,3),se=round(S,3),P=P,k=k,neg=int((np.array(bs)<0).sum()),per_cohort=dict(zip(cs,np.round(bs,2))))
P_=D[D.pat].copy(); P_['s2']=(P_.stage-2)**2; P_['adv']=(P_.stage>=3).astype(int); P_['hep']=P_.groupby('cohort').wNNLS_Hepatocyte.transform(lambda x:(x-x.mean())/x.std())
rows=[meta_fit('A ~ stage + s2','s2',P_),
      meta_fit('A ~ stage + s2 + hep','s2',P_),
      meta_fit('A ~ stage + s2 + C','s2',P_),
      meta_fit('A ~ nas + stage','stage',P_),
      meta_fit('A ~ nas + adv','adv',P_),
      meta_fit('A ~ nas + adv + hep','adv',P_),
      meta_fit('A ~ nas + adv + C','adv',P_),
      meta_fit('hep ~ stage','stage',P_),
      meta_fit('A ~ hep','hep',P_)]
R=pd.DataFrame(rows); pd.set_option('display.width',250,'display.max_colwidth',120); print(R.to_string())

# %% cell 97
import re
def meta_fit(f,term,d,minn=25,extra=()):
    bs=[];ses=[];cs=[];ns=[]
    vars_=[v for v in d.columns if re.search(r'\b'+re.escape(v)+r'\b',f)]
    for c,g in d.groupby('cohort'):
        g=g.dropna(subset=vars_)
        if len(g)<minn: continue
        try:
            r=smf.ols(f,g).fit()
            if term in r.params and np.isfinite(r.bse[term]) and r.bse[term]>0: bs.append(r.params[term]);ses.append(r.bse[term]);cs.append(c);ns.append(len(g))
        except Exception as e: pass
    if not bs: return dict(model=f,term=term,k=0)
    B,S,P,k=dl(bs,ses); return dict(model=f,term=term,beta=round(B,3),se=round(S,3),P=float('%.3g'%P),k=k,n=sum(ns),neg=int((np.array(bs)<0).sum()),per_cohort=dict(zip([c[3:] for c in cs],np.round(bs,2))))
rows=[meta_fit(f,t,P_) for f,t in [('A ~ stage + s2','s2'),('A ~ stage + s2 + hep','s2'),('A ~ stage + s2 + C','s2'),
      ('A ~ nas + adv','adv'),('A ~ nas + adv + hep','adv'),('A ~ nas + adv + C','adv'),('hep ~ stage','stage'),('hep ~ nas','nas'),('A ~ nas + stage + hep','hep')]]
R1=pd.DataFrame(rows); print(R1.to_string())
# ---- NAS components
comp=[]
m=M[M.cohorte=='GSE130970']; 
c1=pd.DataFrame({'sample':m.index,'ste':pd.to_numeric(m['steatosis grade'],errors='coerce'),'inf':pd.to_numeric(m['lobular inflammation grade'],errors='coerce'),'bal':pd.to_numeric(m['cytological ballooning grade'],errors='coerce')})
m=meta('GSE281797'); c2=pd.DataFrame({'sample':m.index,'ste':pd.to_numeric(m['steatosis grade']),'inf':pd.to_numeric(m['inflammation grade']),'bal':pd.to_numeric(m['ballooning grade']),'t2d':pd.to_numeric(m['diabetes']),'bmi':pd.to_numeric(m['body mass_index'])})
CP=D.merge(pd.concat([c1,c2]),on='sample'); print(CP.groupby('cohort').size().to_dict(), CP[['ste','inf','bal']].notna().mean().round(2).to_dict())
for c,g in CP.groupby('cohort'):
    g=g.dropna(subset=['ste','inf','bal'])
    for y in ['A','C']:
        r=smf.ols(f'{y} ~ ste + inf + bal + stage',g).fit()
        print(c,y,'n',len(g),{k:(round(r.params[k],2),float('%.2g'%r.pvalues[k])) for k in ['ste','inf','bal','stage']},'R2',round(r.rsquared,2))
        print('   spearman',{k:round(stats.spearmanr(g[k],g[y])[0],2) for k in ['ste','inf','bal','stage']})
g=CP[CP.cohort=='GSE281797']
for y in ['A','C']:
    r=smf.ols(f'{y} ~ nas + stage + t2d + bmi',g).fit(); print('T2D/BMI',y,{k:(round(r.params[k],2),float('%.2g'%r.pvalues[k])) for k in ['nas','stage','t2d','bmi']})
CP.to_csv(f'{W}/.cache/openq_CP.csv',index=False)

# %% cell 98
m=meta('GSE281797'); s281=D[D.cohort=='GSE281797']['sample'].tolist(); print(s281[:3], list(m.index[:3]), len(s281), len(m))
X=pd.read_csv(f'{W}/.cache/geo/GSE281797_GeneCount.txt.gz',sep='\t',index_col=0,nrows=3).select_dtypes('number'); print(list(X.columns[:3]), set(s281)<=set(X.columns))
if len(set(X.columns)&set(m.index))<10: m.index=X.columns[:len(m)]
c2=pd.DataFrame({'sample':m.index,'ste':pd.to_numeric(m['steatosis grade']),'infl':pd.to_numeric(m['inflammation grade']),'bal':pd.to_numeric(m['ballooning grade']),'t2d':pd.to_numeric(m['diabetes']),'bmi':pd.to_numeric(m['body mass_index'])})
c1=c1.rename(columns={'inf':'infl'})
CP=D.merge(pd.concat([c1,c2]),on='sample'); print(CP.groupby('cohort').size().to_dict())
# sanity: components sum = nas
print((CP.ste+CP.infl+CP.bal-CP.nas).abs().groupby(CP.cohort).mean())
out=[]
for c,g in CP.groupby('cohort'):
    g=g[g.stage>=0].dropna(subset=['ste','infl','bal'])
    for y in ['A','C']:
        r=smf.ols(f'{y} ~ ste + infl + bal + stage',g).fit()
        for k in ['ste','infl','bal','stage']:
            out.append(dict(cohort=c,score=y,n=len(g),term=k,beta=round(r.params[k],3),se=round(r.bse[k],3),P=float('%.2g'%r.pvalues[k]),spearman=round(stats.spearmanr(g[k],g[y])[0],2),R2=round(r.rsquared,2)))
O=pd.DataFrame(out); print(O.to_string())
for (y,k),g in O.groupby(['score','term']):
    B,S,P,_=dl(g.beta,g.se); print(y,k,'meta beta %.2f se %.2f P %.2g'%(B,S,P))
g=CP[(CP.cohort=='GSE281797')]
for y in ['A','C']:
    r=smf.ols(f'{y} ~ nas + stage + t2d + bmi',g).fit(); print('T2D/BMI',y,len(g),{k:(round(r.params[k],2),float('%.2g'%r.pvalues[k])) for k in ['nas','stage','t2d','bmi']})
CP.to_csv(f'{W}/.cache/openq_CP.csv',index=False)

# %% cell 99
import sys
# ---- score-level sex tests
P_=D[D.pat].copy(); P_['male']=(P_.sex=='M').astype(float).where(P_.sex.notna()); P_['old']=(P_.age>=51).astype(float).where(P_.age.notna())
rows=[meta_fit(f,t,P_) for f,t in [('A ~ nas + stage + male','male'),('C ~ nas + stage + male','male'),('A ~ nas*male + stage','nas:male'),('C ~ stage*male + nas','stage:male')]]
Fw=P_[P_.sex=='F']; Mm=P_[P_.sex=='M']
rows+=[meta_fit(f,t,Fw,minn=15) for f,t in [('A ~ nas + stage + old','old'),('C ~ nas + stage + old','old')]]
rows+=[meta_fit(f,t,Mm,minn=15) for f,t in [('A ~ nas + stage + old','old'),('C ~ nas + stage + old','old')]]
R3=pd.DataFrame(rows); R3.insert(0,'subset',['all']*4+['women']*2+['men']*2); print(R3.to_string())
print(Fw.groupby('cohort').old.agg(['sum','count']).T)
# ---- expression for masculinisation
sys.argv=['x',f'{W}/.cache/ls-run',f'{W}/.cache/geo',f'{W}/.cache/geo_series.pkl',f'{W}/.cache/b7',f'{W}/.cache/tmp22']
os.chdir(f'{W}/.cache/ls-run'); exec(src)
E={}
for acc in ['GSE130970','GSE162694','GSE174478','GSE281797','GSE193066','GSE192959','GSE193080']:
    X,m,isc=load(acc); X=to_ids(X.copy()) if not str(X.index[0]).startswith('ENSG') or True else X
    X=X.loc[:,~X.columns.duplicated()]
    L=np.log2(X/X.sum()*1e6+1) if isc else np.log2(X+1)
    L=L[(L.mean(1)>1)]; E[acc]=L; print(acc,L.shape,isc,len(set(L.columns)&set(D['sample'])))
pickle.dump(E,open(f'{W}/.cache/openq_E.pkl','wb'))

# %% cell 100
import pyannotables as pa
T=pa.tables()['homo_sapiens-GRCh38-ensembl100']; print(type(T))
T=T if isinstance(T,pd.DataFrame) else T.to_pandas() if hasattr(T,'to_pandas') else pd.DataFrame(T)
chrom=T.reset_index().drop_duplicates('gene_id').set_index('gene_id')['Chromosome'].astype(str) if 'gene_id' in T.reset_index().columns else None
print(T.reset_index().columns.tolist()[:12]); print(chrom.value_counts().head(3))
auto={g for g,c in chrom.items() if c.replace('chr','') not in ('X','Y','MT')}
def sex_t(acc):
    L=E[acc]; d=D[(D.cohort==acc)&D.sex.notna()&(D.stage>=0)].set_index('sample'); s=[c for c in L.columns if c in d.index]
    Xd_=np.column_stack([np.ones(len(s)),(d.loc[s,'sex']=='M').astype(float),d.loc[s,'nas'],d.loc[s,'stage']])
    Y=L[s].values.T; b,res,rk,sv=np.linalg.lstsq(Xd_,Y,rcond=None); r=Y-Xd_@b; s2=(r**2).sum(0)/(len(s)-4); se=np.sqrt(s2*np.linalg.inv(Xd_.T@Xd_)[1,1])
    return pd.Series(b[1]/se,index=L.index)
TS=pd.DataFrame({a:sex_t(a) for a in E}); TS=TS[TS.index.isin(auto)]
print(TS.shape, TS.corr(method='spearman').round(2).values[np.triu_indices(7,1)].round(2))
res=[];per=[]
for test in E:
    tr=[a for a in E if a!=test]; z=(TS[tr].dropna(thresh=len(tr)-1).sum(1)/np.sqrt(TS[tr].notna().sum(1))).dropna()
    z=z[z.index.isin(E[test].index)]; up=z.nlargest(100).index; dn=z.nsmallest(100).index
    L=E[test]; Z=L.sub(L.mean(1),axis=0).div(L.std(1)+1e-9,axis=0)
    sc=Z.loc[up].mean()-Z.loc[dn].mean(); d=D[(D.cohort==test)].set_index('sample'); d=d.loc[[c for c in sc.index if c in d.index]].copy(); d['masc']=sc[d.index]; d['masc']=(d.masc-d.masc.mean())/d.masc.std()
    dd=d[d.sex.notna()]; auc=stats.mannwhitneyu(dd.masc[dd.sex=='M'],dd.masc[dd.sex=='F']).statistic/((dd.sex=='M').sum()*(dd.sex=='F').sum())
    d['cohort']=test; per.append(d.reset_index()); res.append((test,round(auc,3)))
print(res)
MS=pd.concat(per); MS=MS[MS.stage>=0]; MS['male']=(MS.sex=='M').astype(float).where(MS.sex.notna()); MS['old']=(MS.age>=51).astype(float).where(MS.age.notna())
MS['mascw']=MS.groupby(['cohort','sex']).masc.transform(lambda x:(x-x.mean())/x.std())
rows=[]
for sub,d in [('women',MS[MS.sex=='F']),('men',MS[MS.sex=='M'])]:
    for f,t in [('mascw ~ nas + stage','nas'),('mascw ~ nas + stage','stage'),('mascw ~ nas + stage + old','old'),('mascw ~ nas + stage + A','A'),('mascw ~ nas + stage + C','C')]:
        r=meta_fit(f,t,d,minn=15); r['subset']=sub; rows.append(r)
R4=pd.DataFrame(rows)[['subset','model','term','beta','se','P','k','n','neg','per_cohort']]; print(R4.to_string())
MS.to_csv(f'{W}/.cache/openq_MS.csv',index=False)

# %% cell 101
print(T.index[:3], T.index.name)
chrom=T['Chromosome'].astype(str); chrom=chrom[~chrom.index.duplicated()]
if not str(chrom.index[0]).startswith('ENSG'):
    sy=T.drop_duplicates('gene_name').set_index('gene_name')['Chromosome'].astype(str); chrom=pd.Series(sy.reindex(NAMES.values).values,index=NAMES.index).dropna()
auto={g for g,c in chrom.items() if c.replace('chr','') not in ('X','Y','MT')}; print(len(auto))
TS=pd.DataFrame({a:sex_t(a) for a in E}); TS=TS[TS.index.isin(auto)]
print(TS.shape, np.round(TS.corr(method='spearman').values[np.triu_indices(7,1)],2))
res=[];per=[]
for test in E:
    tr=[a for a in E if a!=test]; sub=TS[tr].dropna(thresh=len(tr)-1); z=(sub.sum(1)/np.sqrt(sub.notna().sum(1))).dropna()
    z=z[z.index.isin(E[test].index)]; up=z.nlargest(100).index; dn=z.nsmallest(100).index
    L=E[test]; Z=L.sub(L.mean(1),axis=0).div(L.std(1)+1e-9,axis=0)
    sc=Z.loc[up].mean()-Z.loc[dn].mean(); d=D[(D.cohort==test)].set_index('sample'); d=d.loc[[c for c in sc.index if c in d.index]].copy(); d['masc']=sc[d.index]; d['masc']=(d.masc-d.masc.mean())/d.masc.std()
    dd=d[d.sex.notna()]; auc=stats.mannwhitneyu(dd.masc[dd.sex=='M'],dd.masc[dd.sex=='F']).statistic/((dd.sex=='M').sum()*(dd.sex=='F').sum())
    d['cohort']=test; per.append(d.reset_index()); res.append((test,round(auc,3)))
print(res)
MS=pd.concat(per); MS=MS[MS.stage>=0]; MS['male']=(MS.sex=='M').astype(float).where(MS.sex.notna()); MS['old']=(MS.age>=51).astype(float).where(MS.age.notna())
MS['mascw']=MS.groupby(['cohort','sex']).masc.transform(lambda x:(x-x.mean())/x.std())
rows=[]
for sub,d in [('women',MS[MS.sex=='F']),('men',MS[MS.sex=='M'])]:
    for f,t in [('mascw ~ nas + stage','nas'),('mascw ~ nas + stage','stage'),('mascw ~ nas + stage + old','old'),('mascw ~ nas + stage + A','A'),('mascw ~ nas + stage + C','C')]:
        r=meta_fit(f,t,d,minn=15); r['subset']=sub; rows.append(r)
R4=pd.DataFrame(rows)[['subset','model','term','beta','se','P','k','n','neg','per_cohort']]; print(R4.to_string())
MS.to_csv(f'{W}/.cache/openq_MS.csv',index=False)

# %% cell 102
def sex_t(acc):
    L=E[acc]; d=D[(D.cohort==acc)&D.sex.notna()&(D.stage>=0)].set_index('sample'); s=[c for c in L.columns if c in d.index]
    Xd_=np.column_stack([np.ones(len(s)),(d.loc[s,'sex']=='M').astype(float),d.loc[s,'nas'],d.loc[s,'stage']])
    Y=L[s].values.T; b=np.linalg.lstsq(Xd_,Y,rcond=None)[0]; r=Y-Xd_@b; s2=(r**2).sum(0)/(len(s)-4); se=np.sqrt(s2*np.linalg.inv(Xd_.T@Xd_)[1,1])
    return pd.Series(b[1]/(se+1e-12),index=L.index)
TS=pd.DataFrame({a:sex_t(a) for a in E}); TS=TS[TS.index.isin(auto)]
print(TS.shape, np.round(TS.corr(method='spearman').values[np.triu_indices(7,1)],2))
res=[];per=[]
for test in E:
    tr=[a for a in E if a!=test]; sub=TS[tr].dropna(thresh=len(tr)-1); z=(sub.sum(1)/np.sqrt(sub.notna().sum(1))).dropna()
    z=z[z.index.isin(E[test].index)]; up=z.nlargest(100).index; dn=z.nsmallest(100).index
    L=E[test]; Z=L.sub(L.mean(1),axis=0).div(L.std(1)+1e-9,axis=0)
    sc=Z.loc[up].mean()-Z.loc[dn].mean(); d=D[(D.cohort==test)].set_index('sample'); d=d.loc[[c for c in sc.index if c in d.index]].copy(); d['masc']=sc[d.index]; d['masc']=(d.masc-d.masc.mean())/d.masc.std()
    dd=d[d.sex.notna()]; auc=stats.mannwhitneyu(dd.masc[dd.sex=='M'],dd.masc[dd.sex=='F']).statistic/((dd.sex=='M').sum()*(dd.sex=='F').sum())
    d['cohort']=test; per.append(d.reset_index()); res.append((test,round(auc,3)))
print(res)
MS=pd.concat(per); MS=MS[MS.stage>=0]; MS['male']=(MS.sex=='M').astype(float).where(MS.sex.notna()); MS['old']=(MS.age>=51).astype(float).where(MS.age.notna())
MS['mascw']=MS.groupby(['cohort','sex']).masc.transform(lambda x:(x-x.mean())/x.std())
rows=[]
for sub,d in [('women',MS[MS.sex=='F']),('men',MS[MS.sex=='M'])]:
    for f,t in [('mascw ~ nas + stage','nas'),('mascw ~ nas + stage','stage'),('mascw ~ nas + stage + old','old'),('mascw ~ nas + stage + A','A'),('mascw ~ nas + stage + C','C')]:
        r=meta_fit(f,t,d,minn=15); r['subset']=sub; rows.append(r)
R4=pd.DataFrame(rows)[['subset','model','term','beta','se','P','k','n','neg','per_cohort']]; print(R4.to_string())
MS.to_csv(f'{W}/.cache/openq_MS.csv',index=False)

# %% cell 103
o=f'{W}/results/block13'; os.makedirs(o,exist_ok=True)
R1.assign(question='burnt-out').to_csv(f'{o}/Table_O1_burnt_out_activity_vs_hepatocyte_fraction.csv',index=False)
O.to_csv(f'{o}/Table_O2_NAS_components_vs_axes.csv',index=False)
pd.concat([R3,R4.assign(model=R4.model.str.replace('mascw','male_like_score'))]).to_csv(f'{o}/Table_O3_sex_age_male_like_score.csv',index=False)
MS[['sample','cohort','sex','age','stage','nas','A','C','masc']].merge(D[['sample','cohort','wNNLS_Hepatocyte']],on=['sample','cohort']).to_csv(f'{o}/Table_O4_per_sample_scores.csv',index=False)
print(os.listdir(o))