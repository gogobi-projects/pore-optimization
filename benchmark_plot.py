from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
root=Path(__file__).parent
ref=pd.read_csv(root/'benchmark.csv')
d=pd.read_csv(root/'benchmark_access.csv')
ideal=ref.groupby('kind').tail(1).set_index('kind')
assert (ref.porosity-.60).abs().max()<.003
assert (d.path==(d.glass>0)).all()
assert not d.duplicated(['grid','seed','kind','rms']).any()
assert len(d)==288
p=d.query('rms==.09').pivot(index=['grid','seed'],columns='kind',values='access')
for grid in (64,96):
    q=p.loc[grid].iloc[:8]
    print(grid,q.mean(),(q.lt(q.neovius,axis=0)).sum())
print(p.loc[64].lt(p.loc[64].neovius,axis=0).sum())
print(d.query('path'))
curves=d.query('grid==64').groupby(['kind','rms']).agg(access=('access','mean'),changed=('changed','mean'),paths=('path','sum'))
curves.to_csv(root/'benchmark_summary.csv')
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.8))
fig.subplots_adjust(left=.16,right=.96,bottom=.23,top=.76,wspace=.33)
fig.suptitle('Silica coatings at 60% nominal porosity',fontsize=17,weight='bold',y=.96)
labels=['FCC spheres','Rounded cubes','Neovius','Triangular channels']
for i,(name,c) in enumerate(zip(['fcc','rounded','neovius','triangle'],['#006f70','#355693','#bd4c21','#8a909a'])):
    row=ideal.loc[name]
    a.plot([row.Emin,row.Ez],[i,i],color=c,lw=2)
    a.scatter(row.Emin,i,color=c,s=62,zorder=3)
    a.scatter(row.Ez,i,facecolor=('none' if i==0 else 'white'),edgecolor=c,lw=2,s=(165 if i==0 else 62),zorder=4)
    if i<3:
        frame=curves.loc[name]
        b.plot(frame.changed*100,frame.access*100,color=c,lw=2.5,marker=['o','s','^'][i],label=labels[i])
a.set(yticks=range(4),yticklabels=labels,ylim=(3.5,-.5),xlim=(0,.43),title='Ideal film stiffness',xlabel='Young’s modulus relative to solid silica')
b.set(title='Closed pores with wall variations',ylabel='Accessible pore volume (%)',xlabel='Voxels switching solid / air (%)',ylim=(0,35))
b.legend(frameon=False,loc='upper left')
for ax in [a,b]:
    ax.spines[['right','top']].set_visible(False)
    ax.grid(alpha=.2)
fig.text(.16,.07,'●  Weakest direction      ○  Through thickness',fontsize=10)
fig.text(.61,.07,'Means over 16 matched simulated films',fontsize=10)
fig.savefig(root/'benchmark.png',dpi=135)
