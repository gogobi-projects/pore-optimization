"""Compare top-side access under shared spatial perturbations in pore-volume rank."""
from volume import np,pd,root,pore
from rough import metrics,fields
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from scipy.stats import rankdata

@lru_cache(None)
def ranks(kind,n):
    x,y,z=(np.indices((n//2,)*3)+.5)/n
    if kind=='fcc':
        f=np.minimum.reduce([x*x+y*y+z*z,x*x+(.5-y)**2+(.5-z)**2,
           (.5-x)**2+y*y+(.5-z)**2,(.5-x)**2+(.5-y)**2+z*z])
    elif kind=='rounded':
        f=x**4+y**4+z**4
    elif kind=='neovius':
        a,b,c=[np.cos(2*np.pi*t) for t in (x,y,z)]
        f=-np.abs(3*(a+b+c)+4*a*b*c)
    else:
        raise ValueError(kind)
    r=((rankdata(f.round(10),axis=None)-.5)/f.size).reshape(f.shape).astype('f')
    np.testing.assert_array_equal(r<.6,pore(kind,n,.6))
    for axis in range(3):
        r=np.concatenate([r,np.flip(r,axis)],axis=axis)
    return r

def trial(args):
    n,side,seed=args
    noise=fields(n,side,seed)[1]
    rows=[]
    for name in ['neovius','fcc','rounded']:
        score=np.tile(np.roll(ranks(name,n),-round(n*(seed%8)/8),axis=2),(side,side,6))
        initial=score<.6
        for amp in [0,.03,.06,.09]:
            if amp==0:
                mask=initial
            else:
                metric=score-amp*noise
                k=round(.6*metric.size)
                mask=metric<np.partition(metric.ravel(),k)[k]
            assert abs(mask.mean()-.6)<.002
            access,glass=metrics(mask)
            rows.append([n,side,seed,name,amp,mask.mean(),(mask!=initial).mean(),access,glass,glass>0])
    return rows

if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=2) as pool:
        jobs=[(64,2,i) for i in range(16)]+[(96,2,i) for i in range(8)]
        rows=[]
        for j,r in enumerate(pool.map(trial,jobs)):
            rows.extend(r)
            if j%4==3: print(j+1,flush=True)
    df=pd.DataFrame(rows,columns=['grid','side','seed','kind','rms','porosity','changed','access','glass','path'])
    df.to_csv(root/'benchmark_access.csv',index=False)
    print(df.groupby(['grid','kind','rms']).agg(paths=('path','sum'),access=('access','mean'),changed=('changed','mean')).round(4))
