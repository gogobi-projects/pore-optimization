"""Top-exposed finite coatings. Mirror x,y boundaries, impermeable glass below."""
from volume import pore, np,pd,root
from scipy.ndimage import label

def slab(kind,n,p,cut,repeats,defect='none'):
    q = pore(kind,n,p)
    cell = np.concatenate([q,q[:,:,::-1]],axis=2)
    a = np.take(cell,(cut+np.arange(n*repeats))%n,axis=2)
    if defect!='none':
        x,y=np.indices(q.shape[:2])+.5
        r=.025*n
        if defect=='corner':
            a[x*x+y*y<r*r]=True
        elif defect=='middle':
            a[(n/2-x)**2+(n/2-y)**2<r*r]=True
        elif defect=='slit':
            a[x<n*.0125]=True
        else:
            raise ValueError(defect)
    return a

def reach(a):
    ids,num = label(a)
    contact = np.zeros(num+1,bool)
    contact[ids[:,:,0]]=True
    contact[0]=False
    return contact[ids]

def run():
    rows,profiles=[],[]
    for n in [120,160]:
        for kind,p in [('neovius',.65),('neovius',.675),('iwp',.65),('iwp',.675)]:
            for defect in (['none','corner','middle','slit'] if kind=='neovius' and p==.65 else ['none']):
                for cut in range(0,n,n//8):
                    a=slab(kind,n,p,cut,6,defect)
                    for count in ([3,6] if defect=='none' else [6]):
                        void = a[:,:,:n*count]
                        water = reach(void)
                        assert np.all(~water|void)
                        np.testing.assert_array_equal(water[:,:,0],void[:,:,0])
                        depth = water.mean(axis=(0,1))
                        rows.append([kind,n,p,cut/n,defect,count,void.mean(),depth[0],
                                     water.sum()/void.sum(),depth.mean(),depth[-1]])
                        profiles.append(depth.reshape(6*count,-1).mean(axis=1) if n%6==0 else
                            depth.reshape(4*count,-1).mean(axis=1))
            print(kind,n,p,flush=True)
    df = pd.DataFrame(rows,columns=['kind','grid','target','cut','defect','periods','void','open_surface',
                                    'accessible','water_volume','glass_contact'])
    df.to_csv(root/'access.csv',index=False)
    np.savez_compressed(root/'access_depth.npz',**{str(i):v for i,v in enumerate(profiles)})
    print(df.query("grid==160 and periods==6").groupby(['kind','target','defect']).accessible.agg(['min','mean','max']))

if __name__=='__main__':
    test=np.ones((4,4,8),bool)
    test[:,:,3]=False
    assert reach(test).sum()==48
    run()
