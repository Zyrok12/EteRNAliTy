from pathlib import Path
import sys,zipfile,numpy as np,pandas as pd
from scipy.stats import false_discovery_control
import matplotlib.pyplot as plt
out=Path(__file__).resolve().parent / "generated"
out.mkdir(exist_ok=True)
z=zipfile.ZipFile(sys.argv[1] if len(sys.argv)>1 else out.parent/"benchmark_inputs.zip");root=next(i for i in z.namelist() if i.endswith('/results/targets_mvp.tsv')).rsplit('/',1)[0]+'/'
def read(s):return pd.read_csv(z.open(root+s+'.tsv'),sep='\t')
d=read('targets_mvp');d.index=d.pdb_id+'_'+d.label_asym_id
assert d.index.is_unique
names={'boltz2':'Boltz-2','af3':'AF3','chai1':'Chai-1','protenix':'Protenix','openfold3':'OpenFold3'}
for b in 'ACGU':d[b]=d.seqres_seq.str.count(b)
d['called']=d[list('ACGU')].sum(axis=1)
for b in 'ACGU':d[b]=d[b]/d.called
d['GC']=d.G+d.C;d['G-C']=d.G-d.C;d['A-U']=d.A-d.U
rng=np.random.default_rng(128);rows=[]
def Q(x):
 u,s,v=np.linalg.svd(x,full_matrices=False);return u[:,s>1e-8]
def test(y,x,a):
 q=Q(x);r=y-q@(q.T@y);v=Q(a-q@(q.T@a));n=len(x)
 assert v.shape[1]>0 and n>v.shape[1]+q.shape[1]
 def ss(t):return np.sum(t*t,axis=(-1,-2))
 def stat(t):return ss(v.T@t)/(ss(t)-ss(q.T@t))
 obs=stat(r);hits=0
 for _ in range(50):
  idx=rng.permuted(np.tile(np.arange(n),(100,1)),axis=1)
  hits+=sum(stat(r[idx])>=obs-1e-12)
 beta=np.linalg.lstsq(np.c_[x,a],y,rcond=None)[0][-1,0]*.1 if a.shape[1]==1 and y.shape[1]==1 else np.nan
 return obs,(hits+1)/5001,beta
for n in [118,63]:
 t=pd.read_csv(out/f'targets_{n}.csv',index_col=0)
 t=t.join(d[['rfam_id','GC','A','U','C','G','G-C','A-U','called']]);assert t.GC.notna().all()
 t['rep']=~t.clu90.duplicated(); t.to_csv(out/f'composition_{n}.csv')
 D=pd.read_csv(out/f'distances_{n}.csv',index_col=0).loc[t.index,t.index].values
 H=np.eye(n)-1/n;e,U=np.linalg.eigh(-.5*H@(D**2)@H);Y=U[:,e>1e-10]*np.sqrt(e[e>1e-10])
 print(n,t.rfam_id.ne('none').sum(),t.GC.describe().round(3).to_dict())
 models=[k for k in names if k+'_tm' in t]
 for f in ['GC','Composition','Rfam']:
  s=t[t.rep]
  if f=='Rfam':s=s[(s.rfam_id!='none')&s.rfam_id.duplicated(keep=False)]
  l=np.log(s.length.values);l-=l.mean();X=np.c_[np.ones(len(s)),l,l*l]
  a=s[['GC']].values
  if f!='GC':X=np.c_[X,a];a=s[['G-C','A-U']].values
  if f=='Rfam':
   X=np.c_[X,a];a=pd.get_dummies(s.rfam_id,drop_first=True,dtype=float).values;print(s.rfam_id.value_counts())
  for k in ['Sequence space']+models:
   if k=='Sequence space':y=Y[t.index.get_indexer(s.index)];x=X
   else:y=s[[k+'_tm']].values;x=np.c_[X,s[k+'_max_tm']]
   rows.append([n,len(s),names.get(k,k),f,*test(y,x,a)])
r=pd.DataFrame(rows,columns=['cohort','clusters','outcome','factor','partial_R2','p','TM_per_10pp_GC']);r['q']=false_discovery_control(r.p);r.to_csv(out/'tests.csv',index=False);print(r.round(4).to_string(index=False))

# Additional novelty tests
from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt
from scipy.stats import false_discovery_control
from matplotlib.patches import FancyBboxPatch
p=out
models={'chai1':'Chai-1','af3':'AF3','boltz2':'Boltz-2','openfold3':'OpenFold3','protenix':'Protenix'}
rows=[];rng=np.random.default_rng(128)
for n in [118,63]:
 t=pd.read_csv(p/f'composition_{n}.csv');t=t[t.rep]
 for f in ['GC','Composition','Rfam']:
  s=t if f!='Rfam' else t[(t.rfam_id!='none')&t.rfam_id.duplicated(False)]
  l=np.log(s.length.values);l-=l.mean();X=np.c_[np.ones(len(s)),l,l*l];a=s[['GC']].values
  if f!='GC':X=np.c_[X,a];a=s[['G-C','A-U']].values
  if f=='Rfam':X=np.c_[X,a];a=pd.get_dummies(s.rfam_id,drop_first=True,dtype=float).values
  assert np.linalg.matrix_rank(np.c_[X,a])==X.shape[1]+a.shape[1]
  q=np.linalg.qr(X)[0];v=np.linalg.qr(a-q@(q.T@a))[0]
  ix=rng.permuted(np.tile(np.arange(len(s)),(9999,1)),axis=1)
  for k,m in models.items():
   if k+'_group' not in s:continue
   g=s[k+'_group'];assert np.all(g==np.select([s[k+'_max_tm']<=.45,s[k+'_max_tm']<.7],['novel','related'],default='seen'))
   y=pd.get_dummies(g,dtype=float).values;r=y-q@(q.T@y)
   def ss(t):return np.sum(t*t,axis=(-1,-2))
   def stat(t):return ss(v.T@t)/(ss(t)-ss(q.T@t))
   obs=stat(r);pv=(1+sum(stat(r[ix])>=obs-1e-12))/10000
   rows.append([n,m,f,len(s),*(sum(g==b) for b in ['novel','related','seen']),obs,pv])
d=pd.DataFrame(rows,columns=['cohort','outcome','factor','clusters','novel','related','seen','partial_R2','p']);d['q']=false_discovery_control(d.p);print(d.round(4).to_string(index=False));d.to_csv(p/'novelty_tests.csv',index=False)

# Leave-one-family-out sensitivity
rows=[]
for n in [118,63]:
 t=pd.read_csv(out/f'composition_{n}.csv');s=t[t.rep];s=s[(s.rfam_id!='none')&s.rfam_id.duplicated(keep=False)]
 models={'Chai-1':'chai1','AF3':'af3','Boltz-2':'boltz2','OpenFold3':'openfold3','Protenix':'protenix'}
 for m,k in models.items():
  if k+'_tm' not in s:continue
  for fam in s.rfam_id.unique():
   u=s[s.rfam_id!=fam];l=np.log(u.length.values);l-=l.mean();X=np.c_[np.ones(len(u)),l,l*l,u[['GC','G-C','A-U',k+'_max_tm']]];a=pd.get_dummies(u.rfam_id,drop_first=True,dtype=float).values;y=u[k+'_tm'].values
   def err(x):return np.sum((y-x@np.linalg.lstsq(x,y,rcond=None)[0])**2)/(len(y)-np.linalg.matrix_rank(x))
   rows.append([n,m,fam,1-err(np.c_[X,a])/err(X)])

d=pd.DataFrame(rows,columns=['cohort','model','omitted_family','adjusted_partial_R2']);d.to_csv(out/'sensitivity.csv',index=False);print(d.groupby(['cohort','model']).adjusted_partial_R2.agg(['min','max']))
