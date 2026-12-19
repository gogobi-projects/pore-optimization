from wet import np,pd,root,slab,index,reflection
from access import reach
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from scipy.optimize import brentq

def section(ax,p,cut):
    a=slab("neovius",160,p,cut,6)
    w=reach(a)
    labels=a.astype(int)+w.astype(int)
    full=np.concatenate([labels,labels[::-1]],axis=0)
    # Show a slice at fixed y, tiled six times across the field.
    image=np.tile(full[:,30,:].T,(1,6))
    ax.imshow(image,cmap=ListedColormap(["#26415b","#ebeff4","#00abc2"]),vmin=0,vmax=2,interpolation='nearest')
    ax.set(xticks=[],yticks=[],xlabel="Glass backing")
    ax.set_title(f"{p:.1%} porosity",weight="bold")
    ax.set_ylabel("Air side at top")
    ax.text(.5,.04,f"{w.sum()/a.sum():.1%} accessible",ha='center',transform=ax.transAxes,
            color="white",bbox=dict(facecolor="#142c42",edgecolor='none',pad=5))

def run():
    rows=[]
    angles=np.arange(0,76,5)
    for cut in range(0,160,10):
        a=slab('neovius',160,.65,cut,6)
        v,w=[x.mean(axis=(0,1)).reshape(96,-1).mean(axis=1) for x in [a,reach(a)]]
        dry=index(v,0*w,'Bruggeman')
        for name,p in [('Surface cavities',w),('Evenly distributed',v*w.sum()/v.sum())]:
            wet=index(v,p,'Bruggeman')
            def diff(theta):
                return reflection(wet,150,theta)-reflection(dry,150,theta)
            vals=[diff(theta) for theta in angles]
            crossings=[brentq(diff,x,x+5) for x,y,z in zip(angles,vals,vals[1:]) if y*z<0]
            rows.append([cut/160,name,len(crossings),crossings[0] if crossings else np.nan,*vals])
    frame=pd.DataFrame(rows,columns=['cut','placement','crossings','first_deg',*angles])
    frame.to_csv(root/'angle_wet.csv',index=False)
    print(frame.groupby('placement')[['crossings','first_deg']].agg(['min','mean','max']))
    fig=plt.figure(figsize=(12,5.2))
    fig.text(.05,.92,"Where water reaches and how reflection changes",weight='bold',fontsize=17)
    fig.text(.05,.86,"150 nm simulated silica film   /   Cyan shows accessible pores, gray trapped air and navy silica",fontsize=11)
    for i,p in enumerate([.65,.675]):
        section(fig.add_axes([.05+.25*i,.22,.225,.52]),p,20)
    ax=fig.add_axes([.62,.21,.35,.53])
    for label,color in [('Surface cavities','#007b85'),('Evenly distributed','#b35226')]:
        d=frame[frame.placement==label][angles].to_numpy()
        ax.fill_between(angles,d.min(0),d.max(0),color=color,alpha=.13)
        ax.plot(angles,d.mean(0),color=color,lw=2.4,label=label)
    ext=pd.read_csv(root/'overlayer.csv')[[str(a) for a in angles]].mean().to_numpy()
    ax.plot(angles,ext,'--',color='#623d91',lw=2,label='External water layer')
    ax.axhline(0,color='#444',lw=.8,ls=':')
    ax.set(title='65% porosity, equal water volume',xlabel='Incidence angle (degrees)',ylabel='Wet minus dry reflectance (pp)',xlim=(0,75))
    ax.legend(frameon=False,loc='lower left',fontsize=9)
    ax.spines[['top','right']].set_visible(False)
    fig.text(.05,.04,"Sections show one cut with 3D volume labels.   Lines show 16-cut means. Shading gives the range for pore filling.   pp = percentage points.",fontsize=10)
    fig.savefig(root/'water_access.png',dpi=145)
if __name__=='__main__':
    run()
