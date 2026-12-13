"""Recompute patient-level sensitivity analyses using the supplied aggregate input files."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import rankdata,mannwhitneyu
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[1]
T=ROOT/'Source_Data'/'sensitivity'
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
e=pd.read_csv(T/'S1_eligibility_33.csv',index_col=0,float_precision='round_trip')
pb=pd.read_csv(T/'S2_pseudobulk.csv',index_col=0,float_precision='round_trip')
@lru_cache(None)
def designs(n):
 rng=np.random.default_rng(20261213+n)
 return rng.integers(n,size=(2000,n)),rng.random((9999,n)).argsort(axis=1)
cache={}
def calc(d,x,cv,wt=False):
 cols=[x,'regression']+[j for j in cv if j!='U']+(['T_IFN6','Myeloid_IFN6'] if 'U' in cv else [])+(['Myo_n'] if wt else [])
 z=d[cols].dropna();n=len(z)
 meta=dict(n=n,xvar=x,controls='+'.join(cv),patients='|'.join(z.index),weighted=wt)
 if n<12 or z.iloc[:,0].nunique()<2:return dict(**meta,status='insufficient')
 key=(z.values.tobytes(),n,'U' in cv,wt)
 if key in cache:return {**meta,**cache[key]}
 boot,perm=designs(n)
 v=z.values[np.vstack([np.arange(n),boot])]
 w=np.sqrt(v[:,:,-1:]) if wt else np.ones_like(v[:,:,:1])
 r=rankdata(v[:,:,:-1] if wt else v,axis=1)
 if 'U' in cv:
  u=rankdata((r[:,:,-2]/n+r[:,:,-1]/n)/2,axis=1)
  r=np.concatenate([r[:,:,:-2],u[:,:,None]],axis=2)
 C=np.concatenate([np.ones_like(w),r[:,:,2:]],axis=2)*np.sqrt(w)
 pinv=np.linalg.pinv(C,rcond=1e-10)
 xy=r[:,:,:2]*np.sqrt(w)
 res=xy-C@(pinv@xy)
 a,b=res[:,:,0],res[:,:,1]
 norm=lambda a:np.sqrt(np.sum(a*a,axis=1))
 with np.errstate(invalid='ignore',divide='ignore'):
  rho=(a*b).sum(axis=1)/(norm(a)*norm(b));rho[(norm(a)<1e-8)|(norm(b)<1e-8)]=np.nan
  slope=(a*b).sum(axis=1)/(a*a).sum(axis=1)
  slope[norm(a)<1e-8]=np.nan
 perm=perm[:9999 if 'U' in cv else 4999];yp=b[0][perm];yp-=yp@pinv[0].T@C[0].T
 null=yp@a[0]/(norm(a)[0]*norm(yp))
 p=(1+sum(abs(null)>=abs(rho[0])-1e-12))/(len(perm)+1)
 lo,hi=np.nanquantile(rho[1:],[.025,.975])
 val=dict(permutations=len(perm),rho=rho[0],lo=lo,hi=hi,P=p,rank_slope=slope[0],slope_lo=np.nanquantile(slope[1:],.025),slope_hi=np.nanquantile(slope[1:],.975),valid_boot=np.isfinite(rho[1:]).sum(),design_rank=np.linalg.matrix_rank(C[0]),status='OK')
 cache[key]=val
 return {**meta,**val}
def mpr(d,x):
 a,b=[d.loc[d.MPR==i,x].dropna().values for i in [1,0]]
 u,p=mannwhitneyu(a,b,alternative='two-sided',method='asymptotic')
 rng=np.random.default_rng(20261213)
 aa=rng.choice(a,(2000,len(a)));bb=rng.choice(b,(2000,len(b)))
 lo,hi=np.quantile(np.sign(aa[:,:,None]-bb[:,None,:]).mean((1,2)),[.025,.975])
 return dict(n=len(a)+len(b),n_MPR=len(a),n_nonMPR=len(b),median_MPR=np.median(a),median_nonMPR=np.median(b),cliff_delta=2*u/(len(a)*len(b))-1,lo=lo,hi=hi,P=p,patients='|'.join(d.index),xvar=x,status='Mann_Whitney')
s1=[];s2=[];s3=[];hh=[]
adj=['Myo_IFN','Myo_depth'];imm=adj+['U']
for gate in [50,40,30,20,10,0]:
 b=e[e.clean_CAF>=gate]
 for rule in [5,20]:
  y=b[b.Myo_n>=rule]
  for k,x,cv,w in [('All','allCAF_ISG',[],False),('All_IFN','allCAF_ISG',['allCAF_IFN'],False),('Myo','Myo_ISG',[],False),('Myo_adj','Myo_ISG',adj,False),('Myo_immune','Myo_ISG',imm,False),('Myo_WLS','Myo_ISG',adj,True),('Myo_immune_WLS','Myo_ISG',imm,True)]:
   z=b if k.startswith('All') else y
   s1.append(dict(gate=gate,minimum=rule,model=k,**calc(z,x,cv,w)))
  for k,x,z in [('All','allCAF_ISG',b),('Myo','Myo_ISG',y)]:
   for lab,a in [('exact',z.dropna(subset=['regression'])),('all_labels',z)]:
    s1.append(dict(gate=gate,minimum=rule,model='MPR_'+k+'_'+lab,**mpr(a,x)))
  if gate not in [50,40]:continue
  for k,t in pb.groupby('group'):
   if k=='allCAF':continue
   q=b.join(t.add_prefix('sub_'));q=q[q.sub_n>=rule]
   for name,cc in [('raw',[]),('adj',adj),('immune',imm)]:
    comp=calc(q,'Myo_ISG',cc)
    s2.append(dict(gate=gate,minimum=rule,subset=k,model=name,retained=q.loc[q.regression.notna(),'sub_n'].sum(),baseline_same_n=comp.get('rho'),**calc(q,'sub_ISG',[a.replace('Myo_','sub_') for a in cc])))
  for a in ['IFNi','both_i','double_pos']:
   for x,o in [(a,'Myo_ISG'),('Myo_ISG',a)]:
    for lab,cc in [('raw',[]),('mutual',[o]),('adj',adj),('mutual_adj',[o]+adj),('mutual_immune',[o]+imm)]:
     hh.append(dict(gate=gate,minimum=rule,proxy=a,model=lab,nonzero=(y.loc[y.regression.notna(),a]>0).sum(),**calc(y,x,cc)))
 if gate in [50,40]:
  for lim in ([0,20] if gate==50 else [0]):
   z=b[(b.Epi_cells>=lim)&b.regression.notna()&(b.Myo_n>=5)]
   assert z.CNV.notna().all()
   for plus in [False,True]:
    s3.append(dict(gate=gate,epi_min=lim,model='CNV_adj' if plus else 'base',**calc(z,'Myo_ISG',adj+(['CNV'] if plus else []))))
from scipy.stats import false_discovery_control
for rows in [s1,s2,hh]:
 tmp=pd.DataFrame(rows)
 for _,grp in tmp.groupby(['minimum','model'] if rows is s1 else ['minimum','gate','model']):
  grp=grp.dropna(subset=['P'])
  if rows is s1:
   unique=grp.drop_duplicates('patients')
   qq=dict(zip(unique.patients,false_discovery_control(unique.P.to_numpy())))
   for j in grp.index:rows[j]['q_exploratory']=qq[grp.loc[j,'patients']]
  else:
   for j,q in zip(grp.index,false_discovery_control(grp.P.to_numpy())):rows[j]['q_exploratory']=q
for rows,file in [(s1,'S1_threshold_ladder_sensitivity'),(s2,'S2_iCAF_depletion_clinical_models'),(hh,'S2_head_to_head'),(s3,'S3_CNV')]:
 pd.DataFrame(rows).to_csv(OUT/(file+'.csv'),index=False)
print(pd.DataFrame(s3)[['n','model','rho','lo','hi','P']])
print(pd.DataFrame(s1).query("minimum==5 and model=='Myo_adj'")[['gate','n','rho','lo','hi','P']])
