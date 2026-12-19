from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
root=Path(__file__).parent
df=pd.read_csv(root/'loading.csv')
assert len(df)==405
fig,axs=plt.subplots(1,2,figsize=(10,4.9),sharey=True)
fig.subplots_adjust(top=.76,bottom=.24,left=.09,right=.98,wspace=.12)
fig.suptitle('Sliding direction changes which pore shape has lower tensile stress',fontsize=14,weight='bold')
for ax,deg in zip(axs,[0,45]):
    for name,label,c in [('rounded','Rounded cubes','#2054a0'),('fcc','FCC spheres','#00826a'),('neovius','Neovius','#b74921')]:
        g=df[(df.kind==name)&(df.degrees==deg)&(df.ratio<=1)].pivot(index='ratio',columns='grid',values='p99')
        ax.fill_between(g.index,g.min(axis=1),g.max(axis=1),color=c,alpha=.14)
        ax.plot(g.index,g[48],color=c,marker='o',markersize=4,label=label)
    ax.set(title=f'{deg}° from the cell axis',xlabel='Shear stress / normal compression',ylim=(0,9.5))
    ax.axvline(.6,color='#777',ls=':')
    ax.spines[['right','top']].set_visible(False)
    ax.grid(alpha=.14)
axs[0].set_ylabel('99th percentile tensile stress / compression')
axs[0].legend(frameon=False)
fig.text(.09,.055,'Ideal 60% void structures. Lines show the finest grid. Shading spans three grids. Dotted lines mark the 0.60 comparison.',fontsize=9)
fig.savefig(root/'loading.png',dpi=140)
