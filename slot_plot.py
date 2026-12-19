from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
root=Path(__file__).parent
d=pd.read_csv(root/'slot.csv')
def get(level=2,D=780,limit=1800,depth=.15):
    return d[(d.level==level)&(d.D_um2_s==D)&(d.domain_um==limit)&(d.depth_um==depth)].sort_values('width_um')
fine=get()
coarse=get(1)
assert np.all(np.diff(fine.slot_nA)>0)
print('Maximum relative differences for mesh and domain',
      np.max(abs(coarse.slot_nA.values/fine.slot_nA.values-1)),
      np.max(abs(coarse.slot_nA.values/get(1,limit=3600).slot_nA.values-1)))
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.8))
fig.subplots_adjust(top=.75,bottom=.24,left=.08,right=.97,wspace=.30)
fig.suptitle('Could the pilot detect a narrow opening?',weight='bold',fontsize=16)
x=fine.width_um.to_numpy()
a.fill_between(x,get(1,D=500).slot_nA,get(1,D=1000).slot_nA,alpha=.15,color='#00756c')
a.plot(x,get(depth=0).slot_nA,'--',color='#754d8b',label='Flush electrode')
a.plot(x,fine.slot_nA,'o-',color='#00756c',label='150 nm recess')
a.set(xscale='log',xlabel='Opening width (µm)',ylabel='Ideal probe current (nA)',title='Continuous 1 mm slot',ylim=(0,44))
a.legend(frameon=False)
b.bar(np.arange(len(x)),fine.slot_nA/3,color='#294e72')
b.set(xticks=np.arange(len(x)),xticklabels=[f'{i:g}' for i in x],ylabel='Current variation (nA)',xlabel='Opening width (µm)',title='One third of the predicted signal',ylim=(0,13))
b.bar_label(b.containers[0],fmt='%.2f',padding=2)
for ax in (a,b):
    ax.grid(axis='y',alpha=.2)
    ax.set_axisbelow(True)
    ax.spines[['top','right']].set_visible(False)
fig.text(.07,.056,'Model only. Shading varies diffusivity from 500 to 1,000 µm²/s. The 5 nm case extrapolates continuum diffusion.',fontsize=10)
fig.savefig(root/'slot.png',dpi=140)
