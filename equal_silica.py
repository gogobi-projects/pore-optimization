"""Same design silica volume per area. Retain pitch and cut off the bottom."""
from rough import fields,metrics,np,pd,root
from margin import R
from concurrent.futures import ProcessPoolExecutor

def solve_equal(seed):
    base,noise=fields(80,2,seed)
    rows=[]
    for amp in [.12,.24]:
        score=(base+amp*noise)[:,:,:420]
        # 420 / 480 = 0.35 / 0.40, so 60% void uses the same amount as 65% void.
        k=round(.40*score.size)
        mask=score>=np.partition(score.ravel(),k)[k]
        assert abs((~mask).mean()*131.25-52.5)<.001
        vol,bottom=metrics(mask)
        rows.append([seed,amp,vol,bottom,bottom>0])
    return rows

if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=2) as pool:
        data=pd.DataFrame(sum(pool.map(solve_equal,range(24)),[]),columns=['seed','rms','access','glass','path'])
    data.to_csv(root/'equal_silica.csv',index=False)
    print(data.groupby('rms').agg(paths=('path','sum'),mean=('access','mean'),worst=('access','max')))
    n=pd.read_csv(root/'margin.csv').query('n==40 and target==.60').iloc[0].nx
    print('Dry R at 131.25 nm',R(n,131.25,0),R(n,131.25,60))
