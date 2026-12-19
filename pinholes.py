"""One circular bore in an otherwise intact cell array, with variable depth and spacing."""
from rough import np,pd,root,fields,metrics
from scipy.ndimage import label,binary_dilation
from volume import pore

def sheet(n,side,cut):
    a=pore('neovius',n,.65)
    for j in range(3):
        a=np.concatenate([a,np.flip(a,j)],axis=j)
    return np.tile(np.roll(a,-cut,axis=2),(side,side,6))

def study(n,seed):
    a=sheet(n,3,n*seed//8)
    ids,k=label(a)
    wet=np.zeros(k+1,bool)
    wet[ids[:,:,0]]=True
    wet[0]=False
    size=np.bincount(ids.ravel())
    bottom=np.bincount(ids[:,:,-1].ravel(),minlength=k+1)
    assert not bottom[wet].sum()
    outer=np.unique(np.r_[ids[0].ravel(),ids[-1].ravel(),ids[:,0].ravel(),ids[:,-1].ravel()])
    intact=size[wet].sum()/9
    void=a.sum()/9
    rows=[]
    for j,(cx,cy) in enumerate(np.random.default_rng(seed).random((32,2))+1):
        x=(np.arange(3*n)+.5)/n
        disk=(x[:,None]-cx)**2+(x[None,:]-cy)**2<=.025**2
        rim=binary_dilation(disk)
        line=ids[disk]
        around=ids[rim]
        for depth in [3.,5.,5.5,5.75,6.]:
            h=round(depth*n)
            # The drilled column connects every component meeting its wall or floor.
            hit=np.unique(np.r_[around[:,:h].ravel(),line[:,h:h+1].ravel()])
            hit=hit[(hit!=0)&~wet[hit]]
            assert not np.intersect1d(hit,outer).size
            removed=(line[:,:h]==0).sum()
            gained=removed+size[hit].sum()
            area=bottom[hit].sum()+((line[:,-1]==0).sum() if depth==6 else 0)
            for spacing in [3,5,10,20]:
                access=(intact*spacing**2+gained)/(void*spacing**2+removed)
                glass=area/(spacing*n)**2
                if spacing==3 and j==0 and seed in (0,3) and depth in (5.5,6):
                    direct=a.copy()
                    direct[disk,:h]=True
                    np.testing.assert_allclose([access,glass],metrics(direct),atol=1e-10)
                rows.append([n,seed/8,j,cx-1,cy-1,depth,spacing,intact/void,access,glass,area>0])
    return rows

if __name__=='__main__':
    rows=[]
    for n in [80,120]:
        for seed in range(8):
            rows.extend(study(n,seed))
            print(n,seed,flush=True)
    out=pd.DataFrame(rows,columns=['grid','cut','position','x','y','depth','spacing','intact','access','glass','path'])
    out.to_csv(root/'pinholes.csv',index=False)
    print(out.query('spacing==10').groupby(['grid','depth'])[['intact','access','glass','path']].mean())
