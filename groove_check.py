"""Validate the implicit groove thresholds against explicit cuts on weighted-edge graphs."""
from groove import np,pd,root,groove,flood,edges,probes,specimen
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

def direct(mask,links,axis,start,width,depth):
    # Fresh pore graph after removing the groove. All bonds at a cut cell are open.
    cut=np.zeros_like(mask)
    move=np.swapaxes(cut,axis,0)
    move[:,(np.arange(width)+start)%move.shape[1],:depth]=True
    p=mask|cut
    v=np.arange(p.size).reshape(p.shape)
    pairs=[]
    for j in range(3):
        ok=p & np.roll(p,-1,j) & (((links&(1<<j))>0) | cut | np.roll(cut,-1,j))
        if j==2: ok[:,:,-1]=False
        pairs.append(np.stack([v[ok],np.roll(v,-1,j)[ok]]))
    a,b=np.concatenate(pairs,axis=1)
    graph=coo_matrix((np.ones(len(a)),(a,b)),shape=(p.size,p.size))
    labels=connected_components(graph,directed=False)[1].reshape(p.shape)
    return bool(np.intersect1d(labels[:,:,0],labels[:,:,-1]).size)

def test():
    count=0
    rng=np.random.default_rng(750)
    for repeat in range(8):
        mask=rng.random((7,7,10))<(.98 if repeat==0 else .55)
        links=np.zeros_like(mask,dtype=np.uint8)
        for j in range(3):
            available=mask & np.roll(mask,-1,j) & (rng.random(mask.shape)<(.99 if repeat==0 else .52))
            if j==2: available[:,:,-1]=False
            links[available]|=1<<j
        bottom=flood(mask,links,9)
        for axis in (0,1):
            g=groove(bottom.any(axis=axis))
            for width in (1,2,4):
                for start in range(7):
                    dep=g[(np.arange(width)+start)%7].min()
                    for d in range(11):
                        assert direct(mask,links,axis,start,width,d)==(d>=dep)
                        count+=1
    print(count,'explicit cut tests passed')

if __name__=='__main__':
    test()
    rows=[]
    for name in ['rounded','fcc','neovius']:
        mask,noise,cut,off,n=specimen(30,name,0)
        previous=None
        for s in [1,2,4,8]:
            links=edges(mask,noise,cut,off,probes(name,n,s))
            if previous is not None: assert not (links & ~previous).any()
            previous=links
            wet=flood(mask,links,0)
            b=flood(mask,links,mask.shape[-1]-1)
            rows.append([name,s,wet.sum()/mask.sum(),np.where(b)[2].min()])
    data=pd.DataFrame(rows,columns=['kind','sub','access','first_depth'])
    print(data)
    data.to_csv(root/'probe_check.csv',index=False)
