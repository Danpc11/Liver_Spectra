"""Cells 89-92 of the recorded session (asrun/session_record.ipynb), verbatim and in the order they ran.
Not refactored and not re-run as a script: paths point to the scratch folder of the session and some cells call public services
through the session's own clients. Kept as the exact record of how those tables were produced; see extension/README.md."""


# %% cell 89
import os, sys, shutil
W=os.environ['CS_WORKDIR']; R=W+'/results'; os.makedirs(R+'/block12',exist_ok=True); shutil.copy('/home/claude/liver_block1/30_proteome_and_collectri.py',R+'/block12/30_proteome_and_collectri.py')
sys.argv=['x','/mnt/user-data/uploads',R,R+'/block12']
exec(open(R+'/block12/30_proteome_and_collectri.py').read())


# %% cell 90
import os, sys, shutil
W=os.environ['CS_WORKDIR']; R=W+'/results'; os.makedirs(R+'/block12',exist_ok=True); shutil.copy('/home/claude/liver_block1/30_proteome_and_collectri.py',R+'/block12/30_proteome_and_collectri.py')
sys.argv=['x','/mnt/user-data/uploads',R,R+'/block12']
exec(open(R+'/block12/30_proteome_and_collectri.py').read())


# %% cell 91
import os, glob, numpy as np, pandas as pd, openpyxl, warnings
from scipy import stats
warnings.filterwarnings('ignore')
os.makedirs('block12',exist_ok=True); U='/mnt/user-data/uploads/'
D1=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0); GN=D1.drop_duplicates('gene_name').set_index('gene_name')
SETS={'activity up':set(GN.index[GN.A_nas_robust.astype(bool)&(GN.A_nas_z>0)]),'activity down':set(GN.index[GN.A_nas_robust.astype(bool)&(GN.A_nas_z<0)]),'composition up':set(GN.index[GN.U_fib_robust.astype(bool)&(GN.U_fib_z>0)]),'composition down':set(GN.index[GN.U_fib_robust.astype(bool)&(GN.U_fib_z<0)])}
def load(f,sheet):
    wb=openpyxl.load_workbook(glob.glob(U+f)[0],read_only=True); r=list(wb[sheet].iter_rows(values_only=True)); print(sheet,'|',str(r[0][0])[:260]); t=pd.DataFrame(r[3:],columns=r[2]); return t
for f,s in [('*mmc8.xlsx','Supp Table 14'),('*mmc9.xlsx','Supp Table 15')]:
    wb=openpyxl.load_workbook(glob.glob(U+f)[0],read_only=True); print(s,'|',str(list(wb[s].iter_rows(values_only=True))[0][0])[:300])
rows=[]; pd.set_option('display.width',250,'display.max_columns',40)
for f,s,lab in [('*mmc4.xlsx','Supp Table 6','liver-secreted proteome'),('c6d73c46-mmc3.xlsx','Supp Table 2','plasma proteome')]:
    t=load(f,s); g=t.iloc[:,0].astype(str).str.strip(); print(lab,g.value_counts().to_dict()); code=g.map({'No Path':0.0,'MASL':1.0,'MASH':2.0}); X=t.iloc[:,1:].apply(pd.to_numeric,errors='coerce'); ok=code.notna().values; X=X[ok]; code=code[ok].values
    res={}
    for c in X.columns:
        v=X[c].values; m=~np.isnan(v)
        if m.sum()<30: continue
        r=stats.spearmanr(code[m],v[m]); mw=stats.mannwhitneyu(v[m&(code==2)],v[m&(code==0)]) if (m&(code==2)).sum()>4 and (m&(code==0)).sum()>4 else None
        res[str(c).split(';')[0]]={'trend_rho':r[0],'trend_P':r[1],'n':int(m.sum()),'MASH_vs_NoPath_median_diff':np.nanmedian(v[m&(code==2)])-np.nanmedian(v[m&(code==0)]),'MASH_vs_NoPath_P':mw.pvalue if mw else np.nan}
    R=pd.DataFrame(res).T; R=R[~R.index.duplicated()]
    for c in ['A_nas_z','U_fib_z','A_nas_robust','U_fib_robust']: R[c]=GN[c].reindex(R.index)
    R.index.name='gene_name'; R.sort_values('trend_P').round(5).to_csv(f"block12/Table_Q8_{lab.replace(' ','_').replace('-','_')}_DeNardo.csv")
    r_={'dataset':lab,'proteins':len(R),'on the axes':int(R.A_nas_z.notna().sum())}
    for ax in ['A_nas_z','U_fib_z']:
        o=R[ax].notna(); rr=stats.spearmanr(R.trend_rho[o],R.loc[o,ax]); r_[f'rho with {ax}']=round(rr[0],3); r_[f'P {ax}']=rr[1]
    for sn,sel in SETS.items():
        x=R.trend_rho[R.index.isin(sel)]; r_[f'{sn}: share rho>0 (n)']='%.0f%% (%d)'%(100*(x>0).mean(),len(x)) if len(x) else 'none'; r_[f'{sn}: P']=stats.wilcoxon(x).pvalue if len(x)>=6 else np.nan
    rows.append(r_); print(lab,'activity-robust proteins:'); print(R[R.A_nas_robust==True].sort_values('trend_P')[['trend_rho','trend_P','n','A_nas_z']].round(3).head(15).to_string())
Q9=pd.DataFrame(rows); Q9.to_csv('block12/Table_Q9_DeNardo_vs_axes.csv',index=False); print(Q9.T.to_string())


# %% cell 92
import os, glob, numpy as np, pandas as pd, openpyxl
from scipy import stats
U='/mnt/user-data/uploads/'; D1=pd.read_csv('block4/Table_D1_two_axes_meta_per_gene.csv',index_col=0); GN=D1.drop_duplicates('gene_name').set_index('gene_name')
if os.path.exists('block12/Table_Q8_liver_secreted_proteome_DeNardo.csv'): os.replace('block12/Table_Q8_liver_secreted_proteome_DeNardo.csv','block12/Table_Q8_SPEA_plasma_proteome_DeNardo.csv')
q=pd.read_csv('block12/Table_Q9_DeNardo_vs_axes.csv'); q['dataset']=q.dataset.replace({'liver-secreted proteome':'plasma proteome, SPEA enrichment (Supp Table 6)','plasma proteome':'plasma proteome, non-depleted (Supp Table 2)'})
wb=openpyxl.load_workbook(glob.glob(U+'*mmc8.xlsx')[0],read_only=True); r=list(wb['Supp Table 14'].iter_rows(values_only=True)); t=pd.DataFrame(r[3:],columns=r[2]).iloc[:,:6]; t['g']=t.Variable.astype(str).str.split(';').str[0]; t=t.drop_duplicates('g').set_index('g'); t['rho']=pd.to_numeric(t['Spearmans Correlation'],errors='coerce'); t['q']=pd.to_numeric(t['Q-value'],errors='coerce')
print('liver-secreted proteins with a correlation to steatosis %:',len(t),'| significant',int((t.q<0.05).sum()))
for c in ['A_nas_z','U_fib_z','A_nas_robust','U_fib_robust']: t[c]=GN[c].reindex(t.index)
t.index.name='gene_name'; t[['rho','P-value','Valid Pairs','q','A_nas_z','U_fib_z','A_nas_robust','U_fib_robust']].to_csv('block12/Table_Q10_liver_secreted_vs_steatosis_DeNardo.csv')
SETS={'activity up':GN.index[GN.A_nas_robust.astype(bool)&(GN.A_nas_z>0)],'activity down':GN.index[GN.A_nas_robust.astype(bool)&(GN.A_nas_z<0)],'composition up':GN.index[GN.U_fib_robust.astype(bool)&(GN.U_fib_z>0)],'composition down':GN.index[GN.U_fib_robust.astype(bool)&(GN.U_fib_z<0)]}
r_={'dataset':'liver-secreted proteome: correlation with steatosis % (Supp Table 14)','proteins':len(t),'on the axes':int(t.A_nas_z.notna().sum())}
for ax in ['A_nas_z','U_fib_z']:
    o=t[ax].notna()&t.rho.notna(); rr=stats.spearmanr(t.rho[o],t.loc[o,ax]); r_[f'rho with {ax}']=round(rr[0],3); r_[f'P {ax}']=rr[1]
for sn,sel in SETS.items():
    x=t.rho[t.index.isin(sel)].dropna(); r_[f'{sn}: share rho>0 (n)']='%.0f%% (%d)'%(100*(x>0).mean(),len(x)); r_[f'{sn}: P']=stats.wilcoxon(x).pvalue if len(x)>=6 else np.nan
q=pd.concat([q,pd.DataFrame([r_])],ignore_index=True); q.to_csv('block12/Table_Q9_DeNardo_vs_axes.csv',index=False); pd.set_option('display.width',250,'display.max_columns',40); print(q.T.to_string())
a=t[(t.A_nas_robust==True)].sort_values('q'); print(a[['rho','q','A_nas_z']].round(3).head(25).to_string()); print('activity-robust secreted proteins with q<0.05:',int((a.q<0.05).sum()),'| same sign as axis',int(((a.q<0.05)&(np.sign(a.rho)==np.sign(a.A_nas_z))).sum()))
