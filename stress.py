"""Upper-tail tensile stress in periodic ideal structures under unit macroscopic load."""
from volume import np,pd,root,pore,effective,corners,element,D

def stress(mask):
    C,local=effective(mask.astype(float),True,local=True)
    T=local@np.linalg.inv(C)
    # Restore all sign combinations of shear components under axis reflections.
    signs=1-2*corners[:4]
    out=[]
    for x,y,z in signs:
        h=np.array([1,1,1,x*y,y*z,x*z])
        out.append(T*h[None,None,:]*h[None,:,None])
    T=np.concatenate(out)
    np.testing.assert_allclose(T.mean(0)*mask.mean(),np.eye(6),atol=1e-8)
    return T,C

def principal(T,v):
    x,y,z,xy,yz,zx=(T@np.asarray(v)).T
    A=np.array([[x,xy,zx],[xy,y,yz],[zx,yz,z]]).transpose(2,0,1)
    return np.linalg.eigvalsh(A)[:,-1]

loads={'axial':[0,0,1,0,0,0], 'diagonal':[1/3]*6,
       'face':[.5,.5,0,.5,0,0], 'shear':[0,0,0,0,0,1],
       'compression':[0,0,-1,0,0,0], 'combined':[0,0,-1,0,0,.3]}

if __name__=='__main__':
    solid,_=stress(np.ones((3,3,3),bool))
    for k in ['axial','diagonal','face','shear']:
        np.testing.assert_allclose(principal(solid,loads[k]),1.,atol=1e-10)
    ref=pd.read_csv(root/'benchmark.csv').set_index(['kind','n'])
    rows=[]
    for n in [32,40,48]:
        for kind in ['rounded','fcc','neovius']:
            T,C=stress(~pore(kind,n,.60))
            np.testing.assert_allclose(1/np.linalg.inv(C)[2,2],ref.loc[(kind,n),'Ez'],rtol=1e-8)
            for name,v in loads.items():
                q=np.quantile(principal(T,v),[.95,.99,.999])
                rows.append([kind,n,name,*q])
            print(kind,n,flush=True)
    data=pd.DataFrame(rows,columns=['kind','grid','load','p95','p99','p999'])
    print(data.pivot(index=['grid','load'],columns='kind',values='p99').round(3))
    data.to_csv(root/'stress.csv',index=False)
