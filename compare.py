from triangular import np,pd,root,layout,homogenize
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

def compare(filename,key):
    df = pd.read_csv(root/filename)
    a,b = [g.set_index(key) for _,g in df.groupby("shift")]
    assert a.index.equals(b.index)
    out = pd.DataFrame(dict(stiffness=b.E_min/a.E_min,axial=b.E_x/a.E_x,
                            stress=b.stress99/a.stress99,
                            index_gap=np.maximum(abs(b.n_hi-a.n_lo),abs(b.n_lo-a.n_hi))))
    out["passes"] = (out.stiffness>1.1)&(out.index_gap<.005)
    print(filename,out.round(5))
    return out
ideal = compare("triangular.csv","grid")
noise = compare("triangular_disorder.csv","seed")
noise.to_csv(root/"paired.csv")
fig = plt.figure(figsize=(11.8,6.0),layout=None)
fig.subplots_adjust(top=.80,bottom=.12,left=.035,right=.98,hspace=.35,wspace=.32)
gs = fig.add_gridspec(2,3,width_ratios=[1,2,1.45])
polar = fig.add_subplot(gs[:,1],projection="polar")
colors = ["#324a78","#00816c"]
for i,(name,shift,color) in enumerate(zip(["Square","Near-triangular"],[0,30],colors)):
    ax = fig.add_subplot(gs[i,0])
    m = layout(60,shift,-1)
    ax.imshow(m,cmap=ListedColormap([color,"#edf2f6"]),interpolation="nearest")
    ax.set_title(name)
    ax.axis("off")
    S = np.linalg.inv(homogenize(np.where(m,1e-6,1.),True))
    a = np.linspace(0,2*np.pi,361)
    t = np.stack([np.cos(a)**2,np.sin(a)**2,np.sin(a)*np.cos(a)])
    E = 1/np.sum(t*(S@t),axis=0)
    polar.plot(a,E,color=color,lw=2.4)
    polar.fill(a,E,color=color,alpha=.08)
polar.set_rticks([.05,.1,.15])
polar.set_title("Stiffness by loading angle\nRelative to solid silica",pad=9)
ax = fig.add_subplot(gs[:,2])
ax.scatter(noise.index+1,noise.stiffness,color=colors[1],s=50)
ax.axhline(1,color=colors[0],label="Square baseline")
ax.axhline(ideal.loc[60,"stiffness"],color=colors[1],ls="--",label="Ideal spacing")
ax.set(ylim=(0,max(noise.stiffness)*1.17),xticks=range(1,11),xlabel="Paired placement trial",ylabel="Minimum stiffness ratio",title="With pore placement errors")
ax.legend(loc="lower center",frameon=False)
fig.suptitle("Pore arrangement at 65% porosity  |  2D simulation, 60 pixels per pitch",weight="bold")
fig.savefig(root/"lattice.png",dpi=135)
