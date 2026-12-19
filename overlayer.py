"""Check if surface water outside the film can mimic a wet pore signal."""
from wet import np,pd,root,slab,index,weights,wave,reflection
from access import reach
from scipy.optimize import brentq

def coated(indices,angle,external):
    s=np.sin(np.deg2rad(angle))
    n=np.r_[1,1.333,indices,1.52]
    widths=np.r_[external,np.full(len(indices),150/len(indices))]
    k=np.sqrt(n*n-s*s)
    adm=np.stack([k,n*n/k])
    r=(adm[:,:-1]-adm[:,1:])/(adm[:,:-1]+adm[:,1:])
    b=r[:,-1,None]
    for i in reversed(range(len(widths))):
        u=b*np.exp(4j*np.pi*widths[i]*k[i+1]/wave)
        b=(r[:,i,None]+u)/(1+r[:,i,None]*u)
    return 100*np.mean(abs(b)**2,axis=0)@weights

rows=[]
for cut in range(0,160,10):
    a=slab('neovius',160,.65,cut,6)
    v,w=[x.mean(axis=(0,1)).reshape(96,-1).mean(axis=1) for x in [a,reach(a)]]
    dry=index(v,0*w,'Bruggeman')
    d=150*w.mean()
    def delta(theta):
        return coated(dry,theta,d)-coated(dry,theta,0)
    np.testing.assert_allclose(coated(dry,60,0),reflection(dry,150,60),atol=1e-10)
    vals=[delta(a) for a in range(0,76,5)]
    roots=[brentq(delta,5*i,5*i+5) for i in range(15) if vals[i]*vals[i+1]<0]
    rows.append([cut/160,d,vals[0],vals[12],len(roots),roots[0] if roots else np.nan,*vals])
df=pd.DataFrame(rows,columns=['cut','external_nm','delta0','delta60','crossings','first_deg',*range(0,76,5)])
print(df.agg(['min','mean','max']))
df.to_csv(root/'overlayer.csv',index=False)
