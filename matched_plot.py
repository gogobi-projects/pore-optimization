"""Compare the same eight seeds across mesh refinements."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
root=Path(__file__).parent
def read(n):
    return pd.read_csv(root/(n+'.csv'))
raw=[]
for b in (30,40):
    d=read('size_'+str(b))
    m=read('major_'+str(b))
    m=m[m['mode']=='large'].copy()
    m['kind']='dominant'
    raw.extend([d,m])
combined=pd.concat(raw)
paired=combined.query('seed<8 and rms==.09')
assert (paired.porosity-.60).abs().max()<1e-5
reg=read('registration').assign(kind='shifted')
all_runs=pd.concat([paired,reg])
summary=all_runs.groupby(['kind','base']).agg(access=('access','mean'),paths=('path','sum'),trials=('seed','size'),changed=('changed','mean'))
assert summary.trials.eq(8).all()
print(summary.round(4))
summary.to_csv(root/'paired_size.csv')
stress=read('stress')
assert (stress.p95<=stress.p99).all() and (stress.p99<=stress.p999).all()
fig,(a,b)=plt.subplots(1,2,figsize=(12,5))
fig.subplots_adjust(top=.77,bottom=.24,left=.07,right=.98,wspace=.27)
fig.suptitle('Pore shape changes local stress. Thin walls complicate water access.',fontsize=15,weight='bold')
for i,(kind,name,color) in enumerate([('rounded','Rounded cubes','#235398'),('fcc','FCC spheres','#008273'),('neovius','Neovius','#b74921')]):
    s=stress[stress.kind==kind].pivot(index='load',columns='grid',values='p99').loc[['compression','combined','axial','shear']]
    x=np.arange(len(s))+(i-1)*.24
    a.bar(x,s[48],width=.23,color=color,label=name)
    a.vlines(x,s.min(axis=1),s.max(axis=1),color='#182432',lw=2)
a.set(xticks=range(4),xticklabels=['Compression','Combined','Tension','Shear'],ylabel='99th percentile tensile stress / unit load',title='Ideal bulk cells under four loads',ylim=(0,12))
a.legend(frameon=False,fontsize=9)
for i,(grid,color) in enumerate([(30,'#8da9be'),(40,'#253f52')]):
    s=summary.xs(grid,level=1).loc[['rounded','shifted','fcc','neovius','dominant']]
    bars=b.bar(np.arange(5)+.19*(2*i-1),100*s.access,width=.37,color=color,label=['Coarse','Finer'][i])
    b.bar_label(bars,labels=[str(v)+'/8' for v in s.paths],padding=2,fontsize=8)
b.set(xticks=range(5),xticklabels=['Rounded','Rounded\nshifted','FCC','Neovius\nmean','Neovius\nlarge'],ylabel='Mean accessible pore volume (%)',title='Same eight perturbed films per design',ylim=(0,100))
b.legend(frameon=False,fontsize=9)
for ax in [a,b]:
    ax.set_axisbelow(True)
    ax.grid(axis='y',alpha=.2)
    ax.spines[['right','top']].set_visible(False)
fig.text(.065,.055,'Stress bars use the finest grid. Black lines span three grids.    Labels above the access bars count films with a path to glass.',fontsize=10)
fig.savefig(root/'matched.png',dpi=135)
