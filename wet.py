"""Accessible filling scenarios, dry air above the film. No condensation kinetics."""
import pvlib
from access import np,pd,root,slab
spec = pvlib.spectrum.get_reference_spectra().loc[400:1100,'global']
wave=spec.index.to_numpy()
weights=spec.to_numpy()*np.gradient(wave)
weights[[0,-1]]*=.5
weights/=weights.sum()

def index(v,w,model):
    fractions=np.stack([1-v,v-w,w],axis=-1)
    assert fractions.min()>-1e-10
    eps=np.array([1.46,1.,1.333])**2
    if model=='LL':
        a=fractions@((eps-1)/(eps+2))
        return np.sqrt((1+2*a)/(1-a))
    e=(fractions@eps)[...,None]
    for _ in range(6):
        e-=np.sum(fractions*(eps-e)/(eps+2*e),axis=-1,keepdims=True)/np.sum(
            -3*eps*fractions/(eps+2*e)**2,axis=-1,keepdims=True)
    return np.sqrt(e[...,0])

def reflection(indices,thickness,angle):
    s=np.sin(np.deg2rad(angle))
    z=np.sqrt(indices**2-s*s)
    c,g=np.sqrt(1-s*s),np.sqrt(1.52**2-s*s)
    back=np.zeros((2,len(wave)),complex)
    adm=np.vstack([np.array([c,1/c]),np.stack([z,indices**2/z],axis=1),[g,1.52**2/g]])
    r=(adm[:-1]-adm[1:])/(adm[:-1]+adm[1:])
    back[:]=r[-1,:,None]
    for j in reversed(range(len(z))):
        u=back*np.exp(4j*np.pi*thickness*z[j]/len(z)/wave)
        back=(r[j,:,None]+u)/(1+r[j,:,None]*u)
    return 100*np.mean(abs(back)**2,axis=0)@weights

def run():
    data=pd.read_csv(root/'access.csv')
    profiles=np.load(root/'access_depth.npz')
    rows=[]
    for i,r in data.iterrows():
        if r.grid!=160 or r.defect=='middle': continue
        w=profiles[str(i)]
        v=slab(r.kind,r.grid,r.target,round(r.cut*r.grid),1,r.defect).mean(axis=(0,1))
        v=np.tile(v.reshape(4,-1).mean(axis=1),r.periods)
        np.testing.assert_allclose([v.mean(),w.mean()],[r.void,r.water_volume])
        for model in ['Bruggeman','LL']:
            for fill in [0,.25,.5,.75,1]:
                ix=index(v,fill*w,model)
                if fill==0: dry=ix.copy()
                for d in ([120,150,180] if model=='Bruggeman' and fill in [0,1] else [150]):
                    for a in [0,60]:
                        value=reflection(ix,d,a)
                        ref=reflection(dry,d,a)
                        rows.append([i,model,fill,d,a,ref,value,value-ref])
    out=pd.DataFrame(rows,columns=['id','model','fill','nm','angle','dry_R','R','change_pp'])
    out=out.join(data,on='id')
    out.to_csv(root/'wet.csv',index=False)
    print(out.query("model=='Bruggeman' and periods==6 and nm==150 and fill==1").groupby(
        ['kind','target','defect','angle'])[['dry_R','R','change_pp']].mean().round(4))
if __name__=='__main__':
    for a in [0,60]:
        np.testing.assert_allclose(reflection(np.ones(12)*1.16,150,a),reflection(np.array([1.16]),150,a))
    np.testing.assert_allclose(reflection(np.array([1.16]),0,0),100*(.52/2.52)**2)
    run()
