"""Half-voxel registration check using the same continuous noise and geometry."""
from size_match import np,pd,root,metrics
from scipy.stats import rankdata

def check(n,seed):
    # Place samples on the periodic wall midplanes rather than straddling them.
    rng=np.random.default_rng(seed)
    xy=np.arange(8*n)/n
    z=np.arange(6*n)/n
    noise=np.zeros((8*n,8*n,6*n),np.float32)
    for i in range(12):
        k=rng.integers(-8,9,2)
        h=rng.integers(2,8)
        phase=rng.random()
        plane=2*np.pi*(k[0]*xy[:,None]/8+k[1]*xy[None,:]/8+phase)
        depth=2*np.pi*h*z/6
        for f,g,s in [(np.cos,np.cos,1),(np.sin,np.sin,-1)]:
            noise+=s*f(plane).astype('f')[:,:,None]*g(depth).astype('f')[None,None,:]
    noise-=noise.mean()
    noise/=noise.std()
    x=np.minimum(np.arange(n),n-np.arange(n)).astype(float)/n
    f=x[:,None,None]**4+x[None,:,None]**4+x[None,None,:]**4
    r=((rankdata(f.round(10))-.5)/f.size).reshape(f.shape).astype('f')
    score=np.tile(np.roll(r,-round(n*(seed%8)/8),axis=2),(8,8,6))
    base=score<.6
    score-=.09*noise
    k=round(.60*score.size)
    a=score<np.partition(score.ravel(),k)[k]
    access,glass=metrics(a)
    return n,seed,(a!=base).mean(),access,glass,glass>0

if __name__=='__main__':
    rows=[]
    for n in (30,40):
        for seed in range(8):
            rows.append(check(n,seed))
        print(n,flush=True)
    df=pd.DataFrame(rows,columns=['base','seed','changed','access','glass','path'])
    df.to_csv(root/'registration.csv',index=False)
    print(df.groupby('base').agg(access=('access','mean'),paths=('path','sum'),changed=('changed','mean')))
