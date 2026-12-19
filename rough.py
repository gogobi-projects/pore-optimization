"""Perturb the Neovius level set at fixed pore volume. Periodic sides, open top."""
from volume import np,pd,root
from scipy.ndimage import label
from concurrent.futures import ProcessPoolExecutor

def periodic_ids(a):
    ids,k=label(a)
    link=np.arange(k+1)
    for axis in [0,1]:
        u,v=[ids.take(i,axis=axis).ravel() for i in (0,-1)]
        use=(u!=v)&(u>0)&(v>0)
        for i,j in np.unique(np.stack([u[use],v[use]],axis=1),axis=0):
            if link[i]!=link[j]:
                link[link==link[j]]=link[i]
    return ids,link

def metrics(a):
    ids,link=periodic_ids(a)
    top=np.zeros(len(link),bool)
    top[link[ids[:,:,0]]]=True
    top[0]=False
    wet=top[link]
    bottom=wet[ids[:,:,-1]].mean()
    return wet[ids].sum()/a.sum(),bottom

def fields(n,side,seed):
    # Identical continuous modes at every resolution. Variations on roughly a pitch.
    rng=np.random.default_rng(seed)
    xy=(np.arange(side*n)+.5)/n
    z=(np.arange(6*n)+.5)/n
    a=np.cos(2*np.pi*xy).astype('f')
    b=a[None,:,None]
    a=a[:,None,None]
    c=np.cos(2*np.pi*(z+seed%8/8)).astype('f')[None,None,:]
    base=np.abs(3*(a+b+c)+4*a*b*c)
    noise=np.zeros_like(base)
    for i in range(12):
        k=rng.integers(-side,side+1,2)
        h=rng.integers(2,8)
        phase=rng.random()
        planar=2*np.pi*(k[0]*xy[:,None]/side+k[1]*xy[None,:]/side+phase)
        depth=2*np.pi*h*z/6
        for f,g,sign in [(np.cos,np.cos,1),(np.sin,np.sin,-1)]:
            noise+=sign*f(planar).astype('f')[:,:,None]*g(depth).astype('f')[None,None,:]
    noise-=noise.mean()
    noise/=noise.std()
    return base,noise

def trial(args):
    n,side,seed,amps,targets=args
    base,noise=fields(n,side,seed)
    rows=[]
    for amp in amps:
        score=base+amp*noise
        indices=[round((1-p)*score.size) for p in targets]
        tmp=np.partition(score.ravel(),sorted(indices))
        for p,k in zip(targets,indices):
            threshold=tmp[k]
            a=score>=threshold
            assert abs(a.mean()-p)<.001
            access,glass=metrics(a)
            rows.append([n,side,seed,seed%8/8,p,amp,threshold,a.mean(),access,glass,glass>0])
    return rows

def run(jobs,name):
    with ProcessPoolExecutor(max_workers=2) as pool:
        results=[]
        for i,r in enumerate(pool.map(trial,jobs)):
            results.extend(r)
            if i%8==7: print(i+1,'cells',flush=True)
    df=pd.DataFrame(results,columns=['grid','side','seed','cut','target','rms','threshold','void','access','glass','path'])
    df.to_csv(root/name,index=False)
    print(df.groupby(['grid','target','rms']).agg(mean=('access','mean'),worst=('access','max'),paths=('path','sum'),count=('path','size')).round(4))

if __name__=='__main__':
    a=np.zeros((6,6,5),bool)
    a[0,0,:3]=True
    a[-1,0,2:]=True
    assert metrics(a)==(1.,1/36)
    a[0,0,2]=False
    assert metrics(a)==(.4,0.)
    run([(48,2,k,[0,.04,.08,.12,.18],[.65]) for k in range(24)],'rough.csv')
