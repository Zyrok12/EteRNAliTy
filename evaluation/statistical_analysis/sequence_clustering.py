import sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial.distance import squareform
from scipy.cluster.hierarchy import linkage,dendrogram,leaves_list
from scipy.stats import spearmanr
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.lines import Line2D
out=Path(__file__).resolve().parent / "generated"
out.mkdir(exist_ok=True)
z=zipfile.ZipFile(sys.argv[1] if len(sys.argv)>1 else out.parent/"benchmark_inputs.zip")
root=next(i for i in z.namelist() if i.endswith('/results/targets_mvp.fasta')).rsplit('/',1)[0]+'/'
def read(f):return pd.read_csv(z.open(root+f+'.tsv'),sep='\t',index_col=0)
seq={}
for s in z.read(root+'targets_mvp.fasta').decode().split('>')[1:]:
 a,*b=s.split();seq[a]=''.join(b)
shared=read('comparison/shared_targets')
names={'protenix':'Protenix','boltz2':'Boltz-2','openfold3':'OpenFold3','af3':'AF3','chai1':'Chai-1'}
data={k:read(k+'/scores') for k in names}
for k in names:assert np.allclose(shared[k],data[k].loc[shared.index,'tm'])
def edit(a,b):
 masks={}
 for i,x in enumerate(a):masks[x]=masks.get(x,0)|(1<<i)
 p,m,d,h=-1,0,len(a),1<<(len(a)-1)
 for x in b:
  e=masks.get(x,0);v=e|m;t=(((e&p)+p)^p)|e;u=m|~(t|p);w=p&t
  d+=bool(u&h)-bool(w&h);u=(u<<1)|1;w<<=1;p=w|~(v|u);m=u&v
 return d
assert edit('kitten','sitting')==3
rng=np.random.default_rng(42);results=[];summ=[]
groups=['novel','related','seen'];colors=['#cc6044','#d8a22d','#137e79']
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#20344a','svg.fonttype':'none'})
def save(f,name):
 for ext in ['png','svg']:f.savefig(out/(name+'.'+ext),dpi=310,bbox_inches='tight',pad_inches=.16)
 plt.close(f)
for n,ids,models in [(63,sorted(shared.index),list(names)),(118,sorted(seq),['boltz2','af3','chai1'])]:
 assert n==len(ids)
 base=data['af3'].loc[ids,['length','clu90']].copy();L=base.length.to_numpy()
 assert all(len(seq[x])==l for x,l in zip(ids,L))
 D=squareform([edit(seq[a],seq[b])/max(len(seq[a]),len(seq[b])) for i,a in enumerate(ids) for b in ids[i+1:]])
 pd.DataFrame(D,index=ids,columns=ids).to_csv(out/f'distances_{n}.csv')
 Z=linkage(squareform(D),method='average',optimal_ordering=True)
 order=leaves_list(Z);base['leaf_order']=np.argsort(order)+1
 H=np.eye(n)-1/n;ev,U=np.linalg.eigh(-.5*H@(D**2)@H);xy=U[:,::-1][:,:2]*np.sqrt(ev[::-1][:2]);pct=100*ev[::-1][:2]/ev[ev>0].sum()
 base[['PCo1','PCo2']]=xy
 print(n,len(set(seq[x] for x in ids)),base.clu90.nunique(),pct,abs(ev[ev<0].sum())/ev[ev>0].sum(),spearmanr(L,xy[:,0]).statistic)
 reps=np.flatnonzero(~base.clu90.duplicated())
 for key in models:
  df=data[key].loc[ids];assert df.new_to_model.all() and (df.clu90==base.clu90).all()
  g=np.array([groups.index(x) for x in df.similarity_group]);tm=df.tm.to_numpy()
  base[key+'_group']=df.similarity_group;base[key+'_tm']=tm;base[key+'_max_tm']=df.max_tm;base[key+'_max_seqid']=df.max_seqid
  for sel in [np.arange(n),reps]:
   N=len(sel);dis=D[np.ix_(sel,sel)].copy();np.fill_diagonal(dis,np.inf)
   cutoff=np.sort(dis,axis=1)[:,4,None];w=(dis<cutoff)*1.;ties=dis==cutoff;w+=ties*((5-w.sum(1))/ties.sum(1))[:,None];i,j=np.where(w>0);wt=w[i,j]/(5*N)
   perms=np.tile(np.arange(N),(10000,1))
   for lo,hi in [(0,50),(50,100),(100,200),(200,10000)]:
    ix=np.flatnonzero((L[sel]>=lo)&(L[sel]<hi));perms[1:,ix]=rng.permuted(perms[1:,ix],axis=1)
   for label,x in [('same_group',g),('abs_TM_gap',tm)]:
    y=x[sel][perms];a=y[:,i];b=y[:,j];stat=((a==b) if label=='same_group' else abs(a-b))@wt
    p=np.mean(stat>=stat[0]-1e-12) if label=='same_group' else np.mean(stat<=stat[0]+1e-12)
    results.append([n,N,key,label,stat[0],stat[1:].mean(),p])
  for a in range(3):
   for b in range(a,3):
    ii,jj=np.triu_indices(n,1);vals=D[ii,jj][((g[ii]==a)&(g[jj]==b))|((g[ii]==b)&(g[jj]==a))]
    summ.append([n,key,groups[a],groups[b],len(vals),np.median(vals),np.mean(vals)])
 # Orient axis 1 toward increasing length for both figures.
 if spearmanr(xy[:,0],L).statistic<0:xy[:,0]*=-1
 base['PCo1']=xy[:,0]
 M=len(models)
 f,axes=plt.subplots(2,(M+1)//2,figsize=(4.45*((M+1)//2),7.65),sharex=True,sharey=True)
 f.subplots_adjust(left=.085,right=.98,top=.88,bottom=.18,wspace=.10,hspace=.23)
 f.suptitle(f'RNA sequence space  ·  {n} shared targets',fontsize=17,fontweight='bold',y=.98)
 x,y=xy.T
 for ax,key in zip(axes.flat,[None]+models):
  ax.grid(color='#e8edf2',lw=.6);ax.set_axisbelow(True);ax.spines[['left','bottom']].set_color('#c6d0dc');ax.tick_params(labelsize=8,colors='#536277',length=0)
  ax.set_title(names.get(key,'RNA length'),loc='left',fontweight='bold',fontsize=12)
  if key is None:
   a=ax.scatter(x,y,c=L,cmap='viridis',s=39,edgecolor='white',linewidth=.45)
   cb=f.colorbar(a,cax=ax.inset_axes([.31,.16,.34,.035]),orientation='horizontal');cb.ax.tick_params(labelsize=7,length=1);cb.outline.set_visible(False);cb.ax.set_title('nt',fontsize=7,pad=2)
  else:
   v=base[key+'_tm'].to_numpy();b=base[key+'_group'].to_numpy()
   for g,c in zip(groups,colors):
    for k,m in enumerate(['o','^','s']):
     ix=(b==g)&(np.where(v<=.45,0,np.where(v<.70,1,2))==k)
     ax.scatter(x[ix],y[ix],marker=m,c=c,s=43,edgecolor='white',linewidth=.45,alpha=.89)
 f.text(.017,.52,f'PCo2  ({pct[1]:.1f}%)',rotation=90,ha='center',va='center');f.text(.53,.12,f'PCo1  ({pct[0]:.1f}%)',ha='center')
 handles=[Line2D([],[],marker='o',color=c,ls='',label=g.title(),ms=8) for g,c in zip(groups,colors)]+[Line2D([],[],marker=m,color='#35475a',ls='',label=l,ms=7) for m,l in zip('o^s',['TM ≤ 0.45','0.45 < TM < 0.70','TM ≥ 0.70'])]
 f.legend(handles=handles,loc='lower center',ncol=6,frameon=False,fontsize=9,columnspacing=1.3,handletextpad=.3,bbox_to_anchor=(.51,.03));save(f,f'sequence_map_{n}')
 f=plt.figure(figsize=(14,3.8+.77*M))
 gs=f.add_gridspec(2*M+1,1,height_ratios=[4]+[1]*2*M,hspace=.16,left=.14,right=.985,top=.89,bottom=.2)
 ax=f.add_subplot(gs[0]);dendrogram(Z,ax=ax,no_labels=True,link_color_func=lambda _: '#52708a');ax.axis('off');f.suptitle(f'Sequence clustering  ·  {n} shared targets',fontsize=17,fontweight='bold')
 for r,key in enumerate(models):
  g=base[key+'_group'].map(dict(zip(groups,range(3)))).to_numpy()[order];v=base[key+'_tm'].to_numpy()[order]
  for t,row in enumerate([g,v]):
   ax=f.add_subplot(gs[2*r+1+t]);im=ax.imshow(row[None,:],aspect='auto',interpolation='nearest',cmap='viridis' if t else ListedColormap(colors),vmin=0,vmax=1 if t else 2)
   ax.set_yticks([]);ax.set_xticks([]);ax.spines[:].set_visible(False);ax.text(-.01,.5,'TM-score' if t else names[key],transform=ax.transAxes,ha='right',va='center',fontsize=9 if t else 11,fontweight='normal' if t else 'bold')
   if t and r==M-1:ax.set_xticks(np.arange(0,n,5),np.arange(1,n+1,5),fontsize=8);ax.tick_params(length=0);ax.set_xlabel('Target order',fontsize=9)
 f.legend(handles=handles[:3],loc='lower left',bbox_to_anchor=(.13,.027),ncol=3,frameon=False)
 cb=f.colorbar(im,cax=f.add_axes([.60,.06,.33,.022]),orientation='horizontal');cb.ax.set_title('Prediction TM-score',fontsize=9);cb.outline.set_visible(False);save(f,f'clusters_{n}')
 base.to_csv(out/f'targets_{n}.csv')
stats=pd.DataFrame(results,columns=['cohort','units','model','metric','observed','null_mean','p'])
from scipy.stats import false_discovery_control
stats['q_BH']=false_discovery_control(stats.p.to_numpy())
stats.to_csv(out/'neighbour_tests.csv',index=False,float_format='%.6g');print(stats.round(4).to_string(index=False))
pd.DataFrame(summ,columns=['cohort','model','group1','group2','pairs','median_distance','mean_distance']).to_csv(out/'group_distances.csv',index=False)
rows=[]
for n in [63,118]:
 t=pd.read_csv(out/f'targets_{n}.csv',index_col=0)
 D=pd.read_csv(out/f'distances_{n}.csv',index_col=0).values
 for c in [c for c in t if c.endswith('_group')]:
  k=c[:-6];g=t[c].values;L=t.length.to_numpy()
  for a in groups[:2]:
   i,j=np.where((g[:,None]==a)&(g[None,:]=='seen')&(np.minimum.outer(L,L)>=.9*np.maximum.outer(L,L)))
   rows.append([n,k,a,len(i),np.median(D[i,j]) if len(i) else np.nan])
pd.DataFrame(rows,columns=['cohort','model','vs_seen','pairs','median']).to_csv(out/'similar_length.csv',index=False)
