"""Ordered, minimal benchmark and icSHAPE figures; values are from supplied report summaries."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter, MaxNLocator
import numpy as np

OUT=Path(__file__).resolve().parent/'generated'
OUT.mkdir(exist_ok=True)
C={'Native':'#A0A8B4','AF3':'#4F7DBB','Boltz-2':'#329B89','Chai-1':'#D68764','Protenix':'#8469B0','OpenFold3':'#C29743'}
INK='#192C42'; SUB='#627084'; GRID='#E5EAF0'; SIG='#206650'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':SUB,'svg.fonttype':'none','pdf.fonttype':42,'figure.facecolor':'white','savefig.facecolor':'white'})

def save(fig,name):
    for fmt in ['png','svg']: fig.savefig(OUT/f'{name}.{fmt}',dpi=350,facecolor='white')

def clean(ax):
    for side in ['top','right','left']: ax.spines[side].set_visible(False)
    ax.spines['bottom'].set_color('#CAD3DD'); ax.tick_params(axis='both',length=0,pad=7); ax.set_axisbelow(True)

def heading(ax,letter,label):
    ax.set_title(f'{letter}  {label}',loc='left',fontweight='bold',fontsize=15,pad=16,color=INK)

def bars(ax, values, ylab, fmt, limits, ticks, tickformat=None):
    ordered=sorted(values.items(),key=lambda kv:-kv[1]); names,vals=zip(*ordered); pos=np.arange(len(names)); clean(ax)
    ax.bar(pos,vals,color=[C[m] for m in names],width=.62,zorder=3)
    span=limits[1]-limits[0]
    for x,v in enumerate(vals): ax.text(x,v+(span*.021 if v>=0 else -span*.021),fmt(v),ha='center',va='bottom' if v>=0 else 'top',color=INK,fontweight='bold',fontsize=11)
    ax.set_xticks(pos,names,fontsize=11,fontweight='bold'); ax.set_xlim(-.52,len(names)-.48);ax.set_ylim(*limits);ax.set_yticks(ticks)
    if tickformat: ax.yaxis.set_major_formatter(FormatStrFormatter(tickformat))
    ax.yaxis.grid(True,color=GRID,linewidth=.7);ax.set_ylabel(ylab,fontsize=11,fontweight='bold',labelpad=9)
    return {m:i for i,m in enumerate(names)}

def bracket(ax, positions,a,b,y,label,h=.014,offset=.009,fontsize=10):
    i,j=sorted([positions[a],positions[b]]);ax.plot([i,i,j,j],[y-h,y,y,y-h],color=SIG,lw=1.35,solid_capstyle='round',clip_on=False)
    ax.text((i+j)/2,y+offset,label,color=SIG,ha='center',va='bottom',fontsize=fontsize,fontweight='bold')

# icSHAPE: same six RNAs, paired sign tests. Sorted by actual means.
auc={'Native':.804444444444,'AF3':.788888888889,'Boltz-2':.808888888889,'Chai-1':.753055555556}
delta={m:v-auc['Native'] for m,v in auc.items() if m!='Native'}
def shape_a(ax):
    idx=bars(ax,auc,'Mean AUC',lambda v:f'{v:.3f}',(0,1.10),[0,.25,.5,.75,1],'%.2f'); heading(ax,'A','Mean AUC (n = 6)')
    ax.axhline(.5,color='#AEB8C5',ls='--',linewidth=.75,zorder=2)
    bracket(ax,idx,'Boltz-2','Chai-1',.98,'p = 0.03125  *',h=.02,offset=.012)
def shape_b(ax):
    idx=bars(ax,delta,'Mean ΔAUC',lambda v:f'{v:+.3f}',(-.066,.026),[-.06,-.04,-.02,0,.02],'%+.2f');heading(ax,'B','ΔAUC vs native (n = 6)')
    ax.axhline(0,color='#8996A6',ls='--',lw=1,zorder=4)
    bracket(ax,idx,'Boltz-2','Chai-1',.015,'p = 0.03125  *',h=.0017,offset=.0012)
fig,axs=plt.subplots(1,2,figsize=(11.7,5.0),gridspec_kw={'width_ratios':[1.15,1]});fig.subplots_adjust(left=.085,right=.97,bottom=.18,top=.88,wspace=.31);shape_a(axs[0]);shape_b(axs[1]);fig.text(.085,.035,'Paired exact sign tests · * p < 0.05 (unadjusted)',fontsize=9,color=SUB);save(fig,'icshape_ordered');plt.close(fig)
for name,fn in [('icshape_panel_A_ordered',shape_a),('icshape_panel_B_ordered',shape_b)]:
    fig,ax=plt.subplots(figsize=(6.3,4.7));fig.subplots_adjust(left=.15,right=.96,bottom=.18,top=.87);fn(ax);fig.text(.15,.035,'Paired exact sign tests · * p < 0.05 (unadjusted)',fontsize=9,color=SUB);save(fig,name);plt.close(fig)

# Benchmark: TM score medians and exact reported Wilcoxon p-values.
def tm_a(ax):
    idx=bars(ax,{'Boltz-2':.43,'AF3':.37,'Chai-1':.32},'Median TM-score',lambda v:f'{v:.2f}',(0,1.02),np.arange(0,1.01,.2),'%.1f');heading(ax,'A','118 shared targets')
    bracket(ax,idx,'Boltz-2','AF3',.57,r'$p = 2\times10^{-8}$  ***')
    bracket(ax,idx,'AF3','Chai-1',.70,r'$p = 9\times10^{-4}$  ***')
    bracket(ax,idx,'Boltz-2','Chai-1',.84,r'$p = 5\times10^{-15}$  ***')
def tm_b(ax):
    idx=bars(ax,{'Protenix':.49,'Boltz-2':.39,'OpenFold3':.36,'AF3':.33,'Chai-1':.33},'Median TM-score',lambda v:f'{v:.2f}',(0,1.02),np.arange(0,1.01,.2),'%.1f');heading(ax,'B','63 shared targets')
    bracket(ax,idx,'OpenFold3','Chai-1',.49,r'$p = 8\times10^{-4}$  ***',fontsize=9.5)
    for m,y in zip(['Boltz-2','OpenFold3','AF3','Chai-1'],[.60,.70,.80,.90]): bracket(ax,idx,'Protenix',m,y,'***')
fig,axs=plt.subplots(1,2,figsize=(12.8,5.7),gridspec_kw={'width_ratios':[1,1.28]});fig.subplots_adjust(left=.075,right=.975,bottom=.22,top=.87,wspace=.30);tm_a(axs[0]);tm_b(axs[1]);fig.text(.075,.112,'AF3 vs Chai-1 (164 targets): p = 5 × 10⁻⁵ ***',fontsize=9,color=SUB);fig.text(.54,.112,'Protenix vs each other model: p = 4 × 10⁻¹⁰ to 8 × 10⁻⁶.',fontsize=9,color=SIG,fontweight='bold');fig.text(.075,.05,'Paired Wilcoxon · *** p < 0.001 · reported significant comparisons only',fontsize=9,color=SUB);save(fig,'rna_wilcoxon_ordered');plt.close(fig)

# Resource summary (height is peak, segment length is duration, not a time series).
rows=[('Chai-1',20.3,13.4,183),('Protenix',3.5,10.1,63),('AF3',8.1,6.5,165),('OpenFold3',2.0,6.5,63),('Boltz-2',7.2,6.2,127)]
fig,ax=plt.subplots(figsize=(10.8,5.1));fig.subplots_adjust(left=.115,right=.965,top=.90,bottom=.22)
clean(ax);ax.set_xlim(0,23.5);ax.set_ylim(0,16.9);ax.set_xticks([0,5,10,15,20]);ax.set_yticks([0,4,8,12,16]);ax.grid(True,color=GRID,linewidth=.7)
ax.set_xlabel('Total wall time (h)',fontsize=12,fontweight='bold',labelpad=9);ax.set_ylabel('Peak GPU memory (GB)',fontsize=12,fontweight='bold',labelpad=9);ax.axhline(16,color='#AEB8C5',linestyle='--',lw=.8)
ax.text(23.3,16.18,'16 GB',ha='right',va='bottom',fontsize=9,color=SUB)
# Draw exact y values. Equal peaks are differentiated via the dashed OpenFold3 line.
locations={'Chai-1':(20.3,14.2,'center'),'Protenix':(3.75,10.85,'left'),'AF3':(8.35,7.25,'left'),'OpenFold3':(.5,8.35,'left'),'Boltz-2':(7.5,5.20,'left')}
for m,t,mem,n in rows:
    ax.plot([0,t],[mem,mem],color=C[m],lw=3.0 if m!='OpenFold3' else 4.0,ls='--' if m=='OpenFold3' else '-',alpha=.91,zorder=5 if m=='OpenFold3' else 3,solid_capstyle='round');ax.scatter(t,mem,color=C[m],s=85,zorder=6,edgecolor='white',linewidth=1.3)
    tx,ty,ha=locations[m];ax.text(tx,ty,m,color=C[m],fontweight='bold',fontsize=11,ha=ha,va='bottom'); ax.text(tx,ty-.57,f'{t:.1f} h · {mem:.1f} GB · n={n}',color=SUB,fontsize=9,ha=ha,va='bottom')
ax.annotate('',xy=(2,6.5),xytext=(2,7.7),arrowprops={'arrowstyle':'-','color':C['OpenFold3'],'lw':.8})
fig.text(.115,.055,'Tesla V100S · full runs, different target counts · peak memory, not a time trace',fontsize=9,color=SUB);save(fig,'rna_runtime_peak_vram_ordered');plt.close(fig)

fig,ax=plt.subplots(figsize=(8.8,4.6));fig.subplots_adjust(left=.115,right=.97,top=.88,bottom=.20)
bars(ax,{'Chai-1':7.7,'AF3':4.0,'Boltz-2':3.8,'Protenix':3.5,'OpenFold3':2.0},'Total wall time (h)',lambda v:f'{v:.1f}',(0,8.65),[0,2,4,6,8]);ax.set_title('63 shared targets',loc='left',fontweight='bold',fontsize=15,color=INK,pad=12);fig.text(.115,.05,'Tesla V100S · 15 predictions per target',fontsize=9,color=SUB);save(fig,'rna_runtime_shared_63_ordered');plt.close(fig)
