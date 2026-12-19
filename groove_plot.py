"""Convert one-column cuts to 5 nm grooves in the nominal 150 nm slab."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
root=Path(__file__).parent
rows=[]
for base in (30,40):
    d=pd.read_csv(root/f'groove_{base}.csv')
    before=pd.read_csv(root/f'size_{base}.csv').query('rms==.09').set_index(['kind','seed'])
    for (kind,seed,s),g in d.groupby(['kind','seed','sub']):
        assert g.access.nunique()==1 and len(g)==16*base
        if s==1:
            np.testing.assert_allclose(g.access.iloc[0],before.loc[(kind,seed),'access'])
        width=base//5
        v=g.sort_values(['axis','position']).depth.to_numpy().reshape(2,-1)
        v=np.minimum.reduce([np.roll(v,-j,axis=1) for j in range(width)])
        if s==4:
            rows.append([base,kind,seed,g.access.iloc[0],v.min()/(6*base),np.median(v)/(6*base),
                         (v<=base*3).mean(),(v<=4.5*base).mean()])
data=pd.DataFrame(rows,columns=['base','kind','seed','access','first','median_position','at_half','at_three_quarters'])
data.to_csv(root/'groove_summary.csv',index=False)
print(data.groupby(['base','kind']).agg(access=('access','mean'),min=('first','min'),median=('first','median'),
    max=('first','max'),half=('at_half','mean'),deep=('at_three_quarters','mean')).round(4))
shift=pd.read_csv(root/'shifted_groove.csv')
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.8))
fig.subplots_adjust(left=.13,right=.98,top=.76,bottom=.25,wspace=.36)
fig.suptitle("How deep must a groove be to open a path to glass?",fontsize=16,weight='bold')
labels=['Rounded cubes','FCC spheres','Neovius']
for i,(k,c) in enumerate(zip(['rounded','fcc','neovius'],['#2054a0','#00806f','#bf5025'])):
    groups=[data.query('base==40 and kind==@k'),data.query('base==30 and kind==@k'),shift.query('kind==@k')]
    for j,g in enumerate(groups):
        y=i+(j-1)*.22
        lo,mid,hi=np.percentile(g['first']*100,[0,50,100])
        a.plot([lo,hi],[y,y],color=c,lw=1.7)
        a.scatter(mid,y,c=c,s=60,marker=['o','s','^'][j],zorder=4)
    for j,col in enumerate(['at_half','at_three_quarters']):
        pct=100*groups[0][col].mean()
        b.bar(i+(j-.5)*.34,pct,width=.32,color=c,alpha=[.5,1][j])
        b.text(i+(j-.5)*.34,pct+2,f'{pct:.0f}%',ha='center',fontsize=9)
a.set(yticks=range(3),yticklabels=labels,xlim=(-2,101),ylim=(2.5,-.5),title='First path anywhere on each film',xlabel='Groove depth (% of film thickness)')
b.set(xticks=range(3),xticklabels=['Rounded','FCC','Neovius'],ylabel='Groove positions with a path (%)',ylim=(0,110),title='Across all positions on the finer grid')
for ax in [a,b]:
    ax.grid(alpha=.18)
    ax.set_axisbelow(True)
    ax.spines[['top','right']].set_visible(False)
fig.text(.075,.12,'● Finer    ■ Coarse    ▲ Shifted    |    Median and range',fontsize=10)
fig.text(.6,.12,'Light bars at 50% depth, dark bars at 75% depth',fontsize=10)
fig.text(.075,.035,'Eight simulated films per geometry, 60% porosity. Each groove spans the film laterally. A depth of zero means an existing path.',fontsize=9)
fig.savefig(root/'groove.png',dpi=140)
