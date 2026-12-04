"""Cells 82-88 of the recorded session (asrun/session_record.ipynb), verbatim and in the order they ran.
Not refactored and not re-run as a script: paths point to the scratch folder of the session and some cells call public services
through the session's own clients. Kept as the exact record of how those tables were produced; see extension/README.md."""


# %% cell 82
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-bio-omics-datasets/skills/sci-bio-omics-datasets"
exec(open(SKILL_DIR + "/kernel.py").read())
import inspect, json
print(inspect.signature(pride_search_projects))
seen=set()
for q in ['NAFLD liver biopsy','NASH liver tissue human','MASLD liver proteome','steatohepatitis liver human proteomics']:
    try:
        a=pride_search_projects(q); L=[v for v in a.values() if isinstance(v,list)]; L=L[0] if L else []
        print('##',q,{k:v for k,v in a.items() if not isinstance(v,list)})
        for x in L[:15]:
            acc=x.get('accession')
            if acc in seen: continue
            seen.add(acc); print('  ',acc,'|',(x.get('title') or '')[:120],'|',str(x.get('organisms') or x.get('organism'))[:40],'|',str(x.get('submission_date') or x.get('submissionDate'))[:10])
    except Exception as e: print('ERR',q,type(e).__name__,str(e)[:200])


# %% cell 83
SKILL_DIR = "/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-bio-omics-datasets/skills/sci-bio-omics-datasets"
exec(open(SKILL_DIR + "/kernel.py").read())
import urllib.request, json
seen={}
for q in ['NAFLD','NASH','steatohepatitis','MASLD','fatty liver']:
    try:
        a=pride_search_projects(keyword=q, max_records_returned=100); L=[v for v in a.values() if isinstance(v,list)]; L=L[0] if L else []
        print('##',q,a.get('api_total'),len(L))
        for x in L:
            t=(x.get('title') or '')+' '+str(x.get('projectDescription') or x.get('description') or '')
            if x.get('accession') not in seen and ('Homo sapiens' in str(x) ) and any(w in t.lower() for w in ['liver','hepat']): seen[x['accession']]=x
    except Exception as e: print('ERR',q,type(e).__name__,str(e)[:200])
print(len(seen)); 
if seen: print(list(next(iter(seen.values())).keys()))
for k,x in list(seen.items())[:40]: print(k,'|',(x.get('title') or '')[:130],'|',str(x.get('submissionDate') or x.get('publicationDate'))[:10],'|',str(x.get('references') or '')[:60])
for u in ['https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%22proteo-transcriptomic%20map%20of%20non-alcoholic%20fatty%20liver%22&format=json&pageSize=3']:
    try:
        r=json.loads(urllib.request.urlopen(u,timeout=30).read()); print('EuropePMC ok', [(x.get('pmcid'),x.get('title')[:60]) for x in r['resultList']['result']])
    except Exception as e: print('EuropePMC:',type(e).__name__,str(e)[:250])


# %% cell 84
import os, json, urllib.request, urllib.parse, zipfile, io
C=os.environ['CS_WORKDIR']+'/.cache/epmc/'; os.makedirs(C,exist_ok=True)
def search(q):
    u='https://www.ebi.ac.uk/europepmc/webservices/rest/search?query='+urllib.parse.quote(q)+'&format=json&pageSize=3'
    r=json.loads(urllib.request.urlopen(u,timeout=40).read())['resultList']['result']; return [(x.get('pmcid'),x.get('pmid'),x.get('title','')[:90],x.get('journalTitle'),x.get('pubYear')) for x in r]
Q={'collectri':'DOI:10.1093/nar/gkad841','deepMASLD':'DOI:10.1038/s43856-025-00780-3','niu2022':'DOI:10.15252/msb.202210947','mashSecretome':'DOI:10.1016/j.xcrm.2025.102085','govaere':'DOI:10.1038/s42255-023-00775-1','semaglutide':'DOI:10.1038/s41591-025-03799-0'}
for k,q in Q.items():
    try:
        r=search(q); print('\n##',k,r)
        if not r or not r[0][0]: continue
        pmc=r[0][0]; f=C+k+'.zip'
        if not os.path.exists(f):
            try: urllib.request.urlretrieve(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/supplementaryFiles',f)
            except Exception as e: print('  supp:',type(e).__name__,str(e)[:150]); continue
        z=zipfile.ZipFile(f); print('  ',os.path.getsize(f),[(i.filename,i.file_size) for i in z.infolist()][:25])
    except Exception as e: print('ERR',k,type(e).__name__,str(e)[:200])


# %% cell 85
import os, pickle, numpy as np, pandas as pd
from scipy import stats
W=os.environ['CS_WORKDIR']; SEQ=pickle.load(open(W+'/.cache/motif/seqs.pkl','rb')); MAT=pickle.load(open(W+'/.cache/motif/jaspar.pkl','rb')); E3=pd.read_csv('block10/Table_E3_peak_sets.csv',index_col=0)
ids={k:[i for i in E3.index[E3.peak_set==k] if SEQ.get(i)] for k in ['gained with NAS','lost with NAS','background']}; print({k:len(v) for k,v in ids.items()})
IDX=np.full(256,4,dtype=np.int8)
for i,b in enumerate('ACGT'): IDX[ord(b)]=i
ENC={i:IDX[np.frombuffer(SEQ[i].encode(),dtype=np.uint8)] for v in ids.values() for i in v}
def allsc(x,pwm):
    L_=pwm.shape[1]; P5=np.vstack([pwm,np.full((1,L_),pwm.min(axis=0))]); rc=P5[[3,2,1,0,4]][:,::-1]; w=np.lib.stride_tricks.sliding_window_view(x,L_); ar=np.arange(L_); return np.maximum(P5[w,ar].sum(1),rc[w,ar].sum(1))
rows=[]
for nm,(mid,pfm) in MAT.items():
    pr=(pfm+0.2)/(pfm.sum(0)+0.8); pwm=np.log2(pr/0.25); sc={k:[allsc(ENC[i],pwm) for i in v] for k,v in ids.items()}
    thr=np.quantile(np.concatenate(sc['background']),0.999); hit={k:np.array([(s>=thr).sum() for s in v]) for k,v in sc.items()}; kb={k:sum(len(s) for s in v)/1000 for k,v in sc.items()}
    b=int((hit['background']>0).sum()); nb=len(hit['background']); r_={'motif':nm,'JASPAR id':mid,'background peaks with motif (%)':round(100*b/nb,1),'background hits per kb':round(hit['background'].sum()/kb['background'],3)}
    for k in ['gained with NAS','lost with NAS']:
        a=int((hit[k]>0).sum()); na=len(hit[k]); o,p=stats.fisher_exact([[a,na-a],[b,nb-b]]); r_[f'{k}: peaks with motif (%)']=round(100*a/na,1); r_[f'{k}: hits per kb']=round(hit[k].sum()/kb[k],3); r_[f'{k}: odds ratio']=round(o,2); r_[f'{k}: P']=p
    a,c=int((hit['gained with NAS']>0).sum()),int((hit['lost with NAS']>0).sum()); o,p=stats.fisher_exact([[a,250-a],[c,250-c]]); r_['gained vs lost: odds ratio']=round(o,2); r_['gained vs lost: P']=p; rows.append(r_)
T=pd.DataFrame(rows)
for k in ['gained with NAS: P','lost with NAS: P','gained vs lost: P']:
    p=T[k].values; o=np.argsort(p); q=np.empty(len(p)); r=p[o]*len(p)/(np.arange(len(p))+1); q[o]=np.minimum(np.minimum.accumulate(r[::-1])[::-1],1); T[k.replace(': P',': FDR')]=q
T.to_csv('block10/Table_E2b_JASPAR_motifs_empirical_threshold.csv',index=False)
S=T[['motif','background peaks with motif (%)','gained with NAS: peaks with motif (%)','gained with NAS: odds ratio','gained with NAS: FDR','lost with NAS: peaks with motif (%)','lost with NAS: odds ratio','lost with NAS: FDR','gained vs lost: odds ratio','gained vs lost: FDR']].copy(); S.columns=['motif','bg %','G %','G OR','G FDR','L %','L OR','L FDR','GvL OR','GvL FDR']
pd.set_option('display.width',250,'display.max_rows',100); print(S.sort_values('GvL OR').round(3).to_string(index=False))


# %% cell 86
import os, re, quopri, html, io, pandas as pd, numpy as np, pickle
W=os.environ['CS_WORKDIR']; T=W+'/.cache/tx/'
raw=open('/mnt/user-data/uploads/d6947cec-plataforma.txt.mhtml','rb').read(); i=raw.index(b'<pre>'); j=raw.index(b'</pre>',i); txt=quopri.decodestring(raw[i+5:j]).decode('utf-8','replace'); txt=html.unescape(re.sub(r'<[^>]+>','',txt))
lines=[l for l in txt.splitlines() if l and not l.startswith('#')]; print(len(lines)); print(lines[:3])
P=pd.read_csv(io.StringIO('\n'.join(lines)),sep='\t'); print(P.shape, P.columns.tolist()); print(P.head(3).to_string())
c=P[P.columns[-2]].astype(str).str.extract(r'^(chr[^:]+):(\d+)-(\d+)$'); P['chr']=c[0]; P['s']=pd.to_numeric(c[1]); P['e']=pd.to_numeric(c[2]); P['strand']=P[P.columns[1]]; P=P.dropna(subset=['chr','s'])
import pyannotables as pa
g=pa.tables()['homo_sapiens-GRCh37-ensembl100']; g=pd.DataFrame({'gene_id':g.index,'chr':'chr'+g.Chromosome.astype(str).values,'start':g.Start.values,'end':g.End.values,'strand':g.Strand.astype(str).values,'bt':g.gene_biotype.values,'name':g.gene_name.values}).drop_duplicates('gene_id'); print(g.strand.unique()[:4], g.bt.value_counts().head(3).to_dict())
g=g[g.bt=='protein_coding']; g['strand']=g.strand.map({'1':'+','-1':'-','+':'+','-':'-'})
m={}
for (ch,stn),pk in P.groupby(['chr','strand']):
    gg=g[(g.chr==ch)&(g.strand==stn)].sort_values('start')
    if not len(gg): continue
    gs,ge,gi=gg.start.values,gg.end.values,gg.gene_id.values
    for pid,s,e in zip(pk.ID.values,pk.s.values,pk.e.values):
        ov=np.minimum(ge,e)-np.maximum(gs,s)
        k=ov.argmax()
        if ov[k]>0 and ov[k]>=0.5*min(e-s,ge[k]-gs[k]): m[pid]=gi[k]
M=pd.Series(m); print('transcript clusters mapped',len(M),'genes',M.nunique()); M.to_pickle(T+'GPL16686_map.pkl')
X=pd.read_pickle(T+'GSE83452_expr.pkl'); md=pd.read_pickle(T+'GSE83452_meta.pkl'); print(X.shape, X.index[:3].tolist(), float(X.values.min()) if hasattr(X,'values') else '', float(np.nanmax(X.values))); print(md.shape, md.columns.tolist()); print(md.head(4).to_string())
for c_ in md.columns:
    if md[c_].nunique()<12: print(c_, md[c_].value_counts(dropna=False).to_dict())
print('probes in map', X.index.astype(str).isin(M.index.astype(str)).sum())


# %% cell 87
import os, numpy as np, pandas as pd, warnings
from scipy import stats, special
warnings.filterwarnings('ignore')
W=os.environ['CS_WORKDIR']; T=W+'/.cache/tx/'; os.makedirs('block11',exist_ok=True)
X=pd.read_pickle(T+'GSE83452_expr.pkl'); md=pd.read_pickle(T+'GSE83452_meta.pkl'); M=pd.read_pickle(T+'GPL16686_map.pkl'); D1=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0); H1=pd.read_csv('block7/Table_H1_control_signatures_per_gene.csv',index_col=0)
print('unique patient labels',md['sample name'].nunique(),'of',len(md)); print(pd.crosstab([md['type of intervention'],md.time],md['liver status']))
X=X.loc[X.index.isin(M.index)]; G=X.groupby(M.reindex(X.index).values).mean(); G=G.loc[G.index.intersection(D1.index)]; G=G[G.mean(axis=1)>np.quantile(G.mean(axis=1),0.2)]; print('genes',G.shape)
md=md.loc[G.columns]; md['batch']=pd.to_datetime(md['scan date'],errors='coerce').dt.strftime('%Y-%m'); print('scan batches',md.batch.value_counts().to_dict())
def bh(p):
    p=np.asarray(p,float); o=np.argsort(p); q=np.empty(len(p)); r=p[o]*len(p)/(np.arange(len(p))+1); q[o]=np.minimum(np.minimum.accumulate(r[::-1])[::-1],1); return q
def tinv(x):
    y=0.5+1/x
    for _ in range(50):
        tri=special.polygamma(1,y); d=tri*(1-tri/x)/special.polygamma(2,y); y=y+d
        if abs(d/y)<1e-8: break
    return y
def limma(sub,design,coef):
    Y=G[sub.index].values.T; Dm=pd.get_dummies(design,drop_first=True).astype(float); Dm.insert(0,'c',1.0); Dm=Dm.loc[:,Dm.std()>0].assign(c=1.0) if True else Dm; cols=list(Dm.columns); Dv=Dm.values
    XtXi=np.linalg.pinv(Dv.T@Dv); B=XtXi@Dv.T@Y; res=Y-Dv@B; df=len(Y)-np.linalg.matrix_rank(Dv); s2=(res**2).sum(0)/df
    e=np.log(s2)-special.digamma(df/2)+np.log(df/2); em=e.mean(); ev=((e-em)**2).sum()/(len(e)-1)-special.polygamma(1,df/2)
    d0=2*tinv(ev) if ev>0 else np.inf; s02=np.exp(em+special.digamma(d0/2)-np.log(d0/2)) if np.isfinite(d0) else np.exp(em); sp=(d0*s02+df*s2)/(d0+df) if np.isfinite(d0) else np.full_like(s2,s02)
    j=cols.index(coef); t=B[j]/np.sqrt(sp*XtXi[j,j]); p=2*stats.t.sf(np.abs(t),(d0+df) if np.isfinite(d0) else 1e6); return pd.DataFrame({'logFC':B[j],'t':t,'P':p,'FDR':bh(p)},index=G.index)
md['nash']=(md['liver status']=='NASH').astype(float); md['fu']=(md.time=='follow-up').astype(float); md['male']=(md.gender=='male').astype(float); ok=md[md['liver status']!='undefined']
R={}
b=ok[ok.time=='baseline']; R['NASH vs no NASH, baseline']=limma(b,b[['nash','male','type of intervention','batch']],'nash')
for iv,nm in [('BS','bariatric surgery'),('Diet','diet')]:
    s=md[md['type of intervention']==iv]; R[f'follow-up vs baseline, {nm}']=limma(s,s[['fu','male','batch']],'fu')
    s2_=s[(s.time=='follow-up')|(s['liver status']=='NASH')]; R[f'follow-up vs baseline NASH, {nm}']=limma(s2_,s2_[['fu','male','batch']],'fu')
OUT=pd.concat({k:v for k,v in R.items()},axis=1); OUT.columns=[f'{a} | {b_}' for a,b_ in OUT.columns]; OUT.insert(0,'gene_name',D1.gene_name.reindex(OUT.index))
for c in ['A_nas_z','U_fib_z','A_nas_robust','U_fib_robust']: OUT[c]=D1[c].reindex(OUT.index)
OUT.round(5).to_csv('block11/Table_B1_GSE83452_per_gene.csv')
SETS={'activity up':D1.A_nas_robust.astype(bool)&(D1.A_nas_z>0),'activity down':D1.A_nas_robust.astype(bool)&(D1.A_nas_z<0),'composition up':D1.U_fib_robust.astype(bool)&(D1.U_fib_z>0),'composition down':D1.U_fib_robust.astype(bool)&(D1.U_fib_z<0)}
rows=[]
for k,v in R.items():
    r_={'contrast':k,'n':None,'genes FDR<0.05':int((v.FDR<0.05).sum())}
    for ax in ['A_nas_z','U_fib_z']:
        z=D1[ax].reindex(v.index); o=z.notna(); rr=stats.spearmanr(v.t[o],z[o]); r_[f'rho with {ax}']=round(rr[0],3); r_[f'P {ax}']=rr[1]
    for sn,sel in SETS.items():
        t=v.t[v.index.isin(sel.index[sel])]; r_[f'{sn}: median t (share t>0)']='%.2f (%.0f%%, n=%d)'%(t.median(),100*(t>0).mean(),len(t)); r_[f'{sn}: P']=stats.wilcoxon(t).pvalue
    rows.append(r_)
B2=pd.DataFrame(rows).drop(columns='n'); B2.to_csv('block11/Table_B2_GSE83452_contrasts_vs_axes.csv',index=False); pd.set_option('display.width',250,'display.max_columns',40); print(B2.T.to_string())
Z=((G.T-G.mean(axis=1))/G.std(axis=1)).T; f=lambda sel: Z.reindex(sel.index[sel]).dropna().mean()
sc=pd.DataFrame({'activity_score':f(SETS['activity up'])-f(SETS['activity down']),'composition_score':f(SETS['composition up'])-f(SETS['composition down'])})
excl=set(D1.index[D1.A_nas_robust.astype(bool)|D1.U_fib_robust.astype(bool)]); h=H1[(H1.surgery_DEX_padj<0.05)&(H1.surgery_DEX_lfc>0)&~H1.index.isin(excl)].sort_values('surgery_DEX_stat',ascending=False).head(100).index; sc['surgery_score']=Z.reindex(h).dropna().mean()
for c in sc.columns: sc[c]=(sc[c]-sc[c].mean())/sc[c].std()
sc=sc.join(md[['liver status','type of intervention','time','gender']]); sc.index.name='sample'; sc.round(4).to_csv('block11/Table_B3_GSE83452_scores_per_sample.csv')
print(sc.groupby(['type of intervention','time','liver status'])[['activity_score','composition_score','surgery_score']].agg(['size','median']).round(2).to_string())
for iv in ['BS','Diet']:
    s=sc[sc['type of intervention']==iv]
    for c in ['activity_score','composition_score','surgery_score']:
        a,b_=s.loc[s.time=='follow-up',c],s.loc[s.time=='baseline',c]; print(iv,c,'follow-up vs baseline: median diff %.2f, Mann-Whitney P %.2g'%(a.median()-b_.median(),stats.mannwhitneyu(a,b_).pvalue),'| vs baseline NASH only P %.2g'%stats.mannwhitneyu(a,s.loc[(s.time=='baseline')&(s['liver status']=='NASH'),c]).pvalue)
b=sc[(sc.time=='baseline')&(sc['liver status']!='undefined')]
for c in ['activity_score','composition_score','surgery_score']: print('baseline NASH vs no NASH',c,'median diff %.2f P %.2g'%(b.loc[b['liver status']=='NASH',c].median()-b.loc[b['liver status']=='no NASH',c].median(),stats.mannwhitneyu(b.loc[b['liver status']=='NASH',c],b.loc[b['liver status']=='no NASH',c]).pvalue))


# %% cell 88
import os, numpy as np, pandas as pd, warnings
from scipy import stats, special
warnings.filterwarnings('ignore')
W=os.environ['CS_WORKDIR']; T=W+'/.cache/tx/'; os.makedirs('block11',exist_ok=True)
X=pd.read_pickle(T+'GSE83452_expr.pkl'); md=pd.read_pickle(T+'GSE83452_meta.pkl'); M=pd.read_pickle(T+'GPL16686_map.pkl'); D1=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0); H1=pd.read_csv('block7/Table_H1_control_signatures_per_gene.csv',index_col=0)
X.index=X.index.astype(str); M.index=M.index.astype(float).astype(int).astype(str) if not isinstance(M.index[0],str) else M.index.str.replace(r'\.0$','',regex=True)
X=X.loc[X.index.isin(M.index)]; G=X.groupby(M.reindex(X.index).values).mean(); G=G.loc[G.index.intersection(D1.index)]; G=G[G.mean(axis=1)>np.quantile(G.mean(axis=1),0.2)]; print('genes',G.shape)
md=md.loc[G.columns]; md['batch']=pd.to_datetime(md['scan date'],errors='coerce').dt.strftime('%Y-%m'); print('scan batches',md.batch.value_counts().to_dict()); print(pd.crosstab(md.batch,[md['type of intervention'],md.time]))
def bh(p):
    p=np.asarray(p,float); o=np.argsort(p); q=np.empty(len(p)); r=p[o]*len(p)/(np.arange(len(p))+1); q[o]=np.minimum(np.minimum.accumulate(r[::-1])[::-1],1); return q
def tinv(x):
    y=0.5+1/x
    for _ in range(50):
        tri=special.polygamma(1,y); d=tri*(1-tri/x)/special.polygamma(2,y); y=y+d
        if abs(d/y)<1e-8: break
    return y
def limma(sub,design,coef):
    Y=G[sub.index].values.T; Dm=pd.get_dummies(design,drop_first=True).astype(float); Dm=Dm.loc[:,Dm.std()>0]; Dm.insert(0,'c',1.0); cols=list(Dm.columns); Dv=Dm.values
    XtXi=np.linalg.pinv(Dv.T@Dv); B=XtXi@Dv.T@Y; res=Y-Dv@B; df=len(Y)-np.linalg.matrix_rank(Dv); s2=(res**2).sum(0)/df
    e=np.log(s2)-special.digamma(df/2)+np.log(df/2); em=e.mean(); ev=((e-em)**2).sum()/(len(e)-1)-special.polygamma(1,df/2)
    d0=2*tinv(ev) if ev>0 else np.inf; s02=np.exp(em+special.digamma(d0/2)-np.log(d0/2)) if np.isfinite(d0) else np.exp(em); sp=(d0*s02+df*s2)/(d0+df) if np.isfinite(d0) else np.full_like(s2,s02)
    j=cols.index(coef); t=B[j]/np.sqrt(sp*XtXi[j,j]); p=2*stats.t.sf(np.abs(t),(d0+df) if np.isfinite(d0) else 1e6); return pd.DataFrame({'logFC':B[j],'t':t,'P':p,'FDR':bh(p)},index=G.index)
md['nash']=(md['liver status']=='NASH').astype(float); md['fu']=(md.time=='follow-up').astype(float); md['male']=(md.gender=='male').astype(float); ok=md[md['liver status']!='undefined']
R={}
b=ok[ok.time=='baseline']; R['NASH vs no NASH, baseline']=limma(b,b[['nash','male','type of intervention','batch']],'nash')
for iv,nm in [('BS','bariatric surgery'),('Diet','diet')]:
    s=md[md['type of intervention']==iv]; R[f'follow-up vs baseline, {nm}']=limma(s,s[['fu','male']],'fu')
    s2_=s[(s.time=='follow-up')|(s['liver status']=='NASH')]; R[f'follow-up vs baseline NASH, {nm}']=limma(s2_,s2_[['fu','male']],'fu')
OUT=pd.concat({k:v for k,v in R.items()},axis=1); OUT.columns=[f'{a} | {b_}' for a,b_ in OUT.columns]; OUT.insert(0,'gene_name',D1.gene_name.reindex(OUT.index))
for c in ['A_nas_z','U_fib_z','A_nas_robust','U_fib_robust']: OUT[c]=D1[c].reindex(OUT.index)
OUT.round(5).to_csv('block11/Table_B1_GSE83452_per_gene.csv')
SETS={'activity up':D1.A_nas_robust.astype(bool)&(D1.A_nas_z>0),'activity down':D1.A_nas_robust.astype(bool)&(D1.A_nas_z<0),'composition up':D1.U_fib_robust.astype(bool)&(D1.U_fib_z>0),'composition down':D1.U_fib_robust.astype(bool)&(D1.U_fib_z<0)}
rows=[]
for k,v in R.items():
    r_={'contrast':k,'genes FDR<0.05':int((v.FDR<0.05).sum())}
    for ax in ['A_nas_z','U_fib_z']:
        z=D1[ax].reindex(v.index); o=z.notna(); rr=stats.spearmanr(v.t[o],z[o]); r_[f'rho with {ax}']=round(rr[0],3); r_[f'P {ax}']=rr[1]
    for sn,sel in SETS.items():
        t=v.t[v.index.isin(sel.index[sel])]; r_[f'{sn}: median t (share t>0)']='%.2f (%.0f%%, n=%d)'%(t.median(),100*(t>0).mean(),len(t)); r_[f'{sn}: P']=stats.wilcoxon(t).pvalue
    rows.append(r_)
B2=pd.DataFrame(rows); B2.to_csv('block11/Table_B2_GSE83452_contrasts_vs_axes.csv',index=False); pd.set_option('display.width',250,'display.max_columns',40); print(B2.T.to_string())
Z=((G.T-G.mean(axis=1))/G.std(axis=1)).T; f=lambda sel: Z.reindex(sel.index[sel]).dropna().mean()
sc=pd.DataFrame({'activity_score':f(SETS['activity up'])-f(SETS['activity down']),'composition_score':f(SETS['composition up'])-f(SETS['composition down'])})
excl=set(D1.index[D1.A_nas_robust.astype(bool)|D1.U_fib_robust.astype(bool)]); h=H1[(H1.surgery_DEX_padj<0.05)&(H1.surgery_DEX_lfc>0)&~H1.index.isin(excl)].sort_values('surgery_DEX_stat',ascending=False).head(100).index; sc['surgery_score']=Z.reindex(h).dropna().mean()
for c in sc.columns: sc[c]=(sc[c]-sc[c].mean())/sc[c].std()
sc=sc.join(md[['liver status','type of intervention','time','gender']]); sc.index.name='sample'; sc.round(4).to_csv('block11/Table_B3_GSE83452_scores_per_sample.csv')
print(sc.groupby(['type of intervention','time','liver status'])[['activity_score','composition_score','surgery_score']].agg(['size','median']).round(2).to_string())
for iv in ['BS','Diet']:
    s=sc[sc['type of intervention']==iv]
    for c in ['activity_score','composition_score','surgery_score']:
        a,b_=s.loc[s.time=='follow-up',c],s.loc[s.time=='baseline',c]; print(iv,c,'follow-up vs baseline: median diff %.2f, Mann-Whitney P %.2g'%(a.median()-b_.median(),stats.mannwhitneyu(a,b_).pvalue),'| vs baseline NASH only P %.2g'%stats.mannwhitneyu(a,s.loc[(s.time=='baseline')&(s['liver status']=='NASH'),c]).pvalue)
b=sc[(sc.time=='baseline')&(sc['liver status']!='undefined')]
for c in ['activity_score','composition_score','surgery_score']: print('baseline NASH vs no NASH',c,'median diff %.2f P %.2g'%(b.loc[b['liver status']=='NASH',c].median()-b.loc[b['liver status']=='no NASH',c].median(),stats.mannwhitneyu(b.loc[b['liver status']=='NASH',c],b.loc[b['liver status']=='no NASH',c]).pvalue))
