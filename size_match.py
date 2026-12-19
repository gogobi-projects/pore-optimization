"""Compare nominally equal cavity volumes with a common film extent and noise field."""
from benchmark_access import ranks
from rough import fields,metrics,np,pd,root
from volume import pore
from scipy.ndimage import label

def cavities(name,n):
    a=pore(name,n,.60)
    for j in range(3):
        a=np.concatenate([a,np.flip(a,j)],axis=j)
    ids,k=label(a)
    groups=np.arange(k+1)
    for j in range(3):
        u,v=ids.take(0,axis=j),ids.take(-1,axis=j)
        for i,l in np.unique(np.stack([u.ravel(),v.ravel()],axis=1),axis=0):
            if i and l:
                groups[groups==groups[l]]=groups[i]
    sizes=np.bincount(groups[ids].ravel())[1:]
    sizes=sizes[sizes>0]
    assert sizes.sum()==a.sum()
    return sizes

def run(base,seeds):
    rows=[]
    designs={'rounded':(base,8,1),'fcc':(round(base*1.6),5,4),'neovius':(base*2,4,8)}
    for name,(n,reps,count) in designs.items():
        sizes=cavities(name,n)
        assert len(sizes)==count and reps*n==8*base
        print(base,name,len(sizes),np.round(sizes/sizes.sum(),4),flush=True)
    for seed in seeds:
        noise=fields(base,8,seed)[1]
        for name,(n,reps,count) in designs.items():
            cell=ranks(name,n)
            offset=round(n*(seed%8)/8)
            score=np.tile(np.take(cell,(np.arange(6*base)+offset)%n,axis=2),(reps,reps,1))
            assert score.shape==noise.shape
            initial=score<.60
            for amplitude in [0,.09]:
                if amplitude:
                    field=score-amplitude*noise
                    k=round(.60*field.size)
                    a=field<np.partition(field.ravel(),k)[k]
                    del field
                else:
                    a=initial
                assert abs(a.mean()-.6)<.01
                access,glass=metrics(a)
                rows.append([base,n,name,seed,amplitude,a.mean(),(a!=initial).mean(),access,glass,glass>0])
            del a,initial,score
        print('seed',seed,flush=True)
    df=pd.DataFrame(rows,columns=['base','pitch','kind','seed','rms','porosity','changed','access','glass','path'])
    print(df.groupby(['base','kind','rms']).agg(access=('access','mean'),paths=('path','sum'),changed=('changed','mean')))
    df.to_csv(root/f'size_{base}.csv',index=False)

if __name__=='__main__':
    run(30,range(16))
    run(40,range(8))
