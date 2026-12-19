from volume import pore,root,np,pd
import matplotlib.pyplot as plt
from skimage.measure import marching_cubes
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
df = pd.read_csv(root/'reflection.csv',index_col=0)
fig = plt.figure(figsize=(12,7.6))
names=['square','triangle','neovius','neovius_adjusted']
titles=['Square channels','Triangular channels','Neovius sheet','Thinner Neovius sheet']
colors=['#52677e','#087b7a','#b05027','#81549e']
fig.text(.05,.95,'How pore layout changes stiffness and reflection',fontsize=19,weight='bold')
fig.text(.05,.91,'Simulated silica in air   /   3D periodic cells   /   Solid regions shown in color',fontsize=11)
for i,(name,title,color) in enumerate(zip(names,titles,colors)):
    m = pore(name.split('_')[0],50 if i>=2 else 60,.675 if i==3 else .65)
    if i<2:
        m = np.repeat(m,30,axis=2)
    for axis in range(3):
        m = np.concatenate([m,np.flip(m,axis)],axis)
    if i==0:
        m = np.tile(m,(2,2,1))
    if i==1:
        m = np.tile(m,(2,1,1))
    pts,faces,_,_ = marching_cubes(np.pad((~m).astype(float),1),.5)
    ax = fig.add_axes([.025+i*.242,.56,.24,.31],projection='3d')
    ax.add_collection3d(Poly3DCollection(pts[faces],facecolors=color,shade=True,linewidths=0))
    ax.set(xlim=(0,m.shape[0]),ylim=(0,m.shape[1]),zlim=(0,m.shape[2]))
    ax.set_box_aspect(m.shape,zoom=1.1)
    ax.view_init(28,-62)
    ax.set_axis_off()
    fig.text(.145+i*.242,.555,title,ha='center',weight='bold',color=color,fontsize=12)
    fig.text(.145+i*.242,.525,f'{df.loc[name,"porosity"]:.1%} void',ha='center')
left = fig.add_axes([.18,.12,.31,.30])
right = fig.add_axes([.61,.12,.35,.30])
for i,(name,color) in enumerate(zip(names,colors)):
    row = df.loc[name]
    left.plot([row.Emin,row.Ez],[i,i],lw=2,color=color)
    left.scatter(row.Emin,i,color=color,s=65,zorder=4)
    left.scatter(row.Ez,i,facecolor="white",edgecolor=color,lw=2,s=65,zorder=4)
    angles = np.arange(0,76,5)
    right.plot(angles,[row[f'R{a}']-df.loc['triangle',f'R{a}'] for a in angles],color=color,lw=2.5)
left.set_yticks(range(4),titles)
left.set(ylim=(3.55,-.55),xlim=(0,.38),xlabel="Young’s modulus relative to solid silica",title="● Weakest direction     ○ Through thickness")
right.set(xlabel="Incidence angle (degrees)",ylabel="Difference (percentage points)",title="Reflectance relative to triangular channels")
for ax in [left,right]:
    ax.grid(axis='x',alpha=.2)
    ax.spines[['top','right']].set_visible(False)
fig.text(.05,.025,'Optical model   /   150 nm dry film on glass, 400–1100 nm solar weighting. Cell illustrations have independent scales.',fontsize=10)
fig.savefig(root/'volume.png',dpi=145)
