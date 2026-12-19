"""Independent shifted sampling, including the walls at cell midplanes."""
from groove import np,pd,root,edges,flood,groove,reference,raw

def trial_shifted(n,seed):
    rng=np.random.default_rng(seed)
    xy=np.arange(8*n)/n
    z=np.arange(6*n)/n
    noise=np.zeros((8*n,8*n,6*n),np.float32)
    for _ in range(12):
        k=rng.integers(-8,9,2)
        h=rng.integers(2,8)
        angle=2*np.pi*(k[0]*xy[:,None]/8+k[1]*xy[None,:]/8+rng.random())
        depth=2*np.pi*h*z/6
        for f,g,s in [(np.cos,np.cos,1),(np.sin,np.sin,-1)]:
            noise+=s*f(angle).astype('f')[:,:,None]*g(depth).astype('f')[None,None,:]
    noise-=noise.mean()
    noise/=noise.std()
    for name,sz in [('rounded',n),('fcc',round(n*1.6)),('neovius',2*n)]:
        t=np.arange(sz)/sz
        table=np.empty((sz,sz,sz,3,3),np.float32)
        for k in range(4):
            v=raw(name,(t+k/(4*sz))[:,None,None],t[None,:,None],t[None,None,:])
            r=np.searchsorted(reference(name),v)/1e6
            if k==0: cell=r.astype('f')
            else:
                for axis in range(3):
                    table[:,:,:,axis,k-1]=r.swapaxes(0,axis)
        offset=round(sz*(seed%8)/8)
        rep=8*n//sz
        score=np.tile(np.take(cell,(np.arange(6*n)+offset)%sz,axis=2),(rep,rep,1))
        score-=.09*noise
        idx=round(score.size*.60)
        cut=np.partition(score.ravel(),idx)[idx]
        a=score<cut
        links=edges(a,noise,cut,offset,table)
        wet=flood(a,links,0)
        bottom=flood(a,links,6*n-1)
        g=np.hstack([groove(bottom.any(axis=i)) for i in (0,1)])
        yield [name,seed,wet.sum()/a.sum(),g.min()/(6*n),g.mean()/(6*n)]

if __name__=='__main__':
    df=pd.DataFrame([r for seed in range(8) for r in trial_shifted(30,seed)],
                    columns=['kind','seed','access','first','mean_depth'])
    df.to_csv(root/'shifted_groove.csv',index=False)
    print(df.groupby('kind').agg(mean_access=('access','mean'),median_first=('first','median'),worst=('first','min')))
