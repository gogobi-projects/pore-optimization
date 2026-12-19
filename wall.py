"""A necessary opening test on every shared face of the rounded-cavity grid."""
from size_match import np,pd,root,fields,ranks
from math import gamma

# At a separating plane the level rank is at least the volume of an
# inscribed L4 ball of radius 1/2. Outside the ball we use the same lower
# bound, so this test deliberately allows some questionable connections.
face_min=gamma(1.25)**3/gamma(1.75)

def test(n,seed):
    noise=fields(n,8,seed)[1]
    offset=round(n*(seed%8)/8)
    r=np.tile(np.roll(ranks('rounded',n),-offset,axis=2),(8,8,6))
    score=r-.09*noise
    k=round(.60*r.size)
    threshold=np.partition(score.ravel(),k)[k]
    a=score<threshold
    del score,r
    # For each boundary, split the graph between adjacent samples by
    # inserting a guard slice. A guard voxel touches only existing pore
    # pairs, and cannot join any labels that did not already touch.
    original=np.ones_like(a)
    for axis,start in enumerate([0,0,offset]):
        i=np.arange(a.shape[axis]-1)
        pos=i[(i+1+start)%n==n//2]
        left=np.take(a,pos,axis=axis)
        right=np.take(a,pos+1,axis=axis)
        mid=(noise.take(pos,axis=axis)+noise.take(pos+1,axis=axis))*.5
        guard=left & right & (face_min-.09*mid<threshold)
        a=np.insert(a,pos+1,guard,axis=axis)
        original=np.insert(original,pos+1,False,axis=axis)
        noise=np.insert(noise,pos+1,mid,axis=axis)
    from rough import periodic_ids
    ids,link=periodic_ids(a)
    top=np.zeros(len(link),bool)
    top[link[ids[:,:,0]]]=True
    top[0]=False
    wet=top[link][ids]
    return n,seed,threshold,(wet & original).sum()/(a & original).sum(),wet[:,:,-1].any()

if __name__=='__main__':
    rows=[]
    for n in [30,40]:
        for seed in range(8):
            rows.append(test(n,seed))
        print(n,face_min,flush=True)
    out=pd.DataFrame(rows,columns=['base','seed','threshold','access','path'])
    for n in [30,40]:
        original=pd.read_csv(root/f'size_{n}.csv').query("seed<8 and kind=='rounded' and rms==.09")
        assert (out.query('base==@n').access.values<=original.access.values+1e-9).all()
    print(out.groupby('base').agg(access=('access','mean'),paths=('path','sum')))
    out.to_csv(root/'wall.csv',index=False)
