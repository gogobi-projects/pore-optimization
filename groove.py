"""Check subvoxel walls and prescribed grooves on the original size-matched masks."""
from functools import lru_cache
from numba import njit
from scipy.ndimage import minimum_filter1d
from size_match import ranks,fields,np,pd,root

def raw(kind,x,y,z):
    if kind=='neovius':
        a,b,c=[np.cos(2*np.pi*u) for u in (x,y,z)]
        return -np.abs(3*(a+b+c)+4*a*b*c)
    x,y,z=[np.minimum(u%1,1-u%1) for u in (x,y,z)]
    if kind=='rounded':
        return x**4+y**4+z**4
    return np.minimum.reduce(np.broadcast_arrays(x*x+y*y+z*z,x*x+(.5-y)**2+(.5-z)**2,
        (.5-x)**2+y*y+(.5-z)**2,(.5-x)**2+(.5-y)**2+z*z))

@lru_cache(None)
def reference(kind):
    x=(np.arange(100)+.5)/200
    return np.sort(raw(kind,x[:,None,None],x[None,:,None],x[None,None,:]).ravel())

@lru_cache(1)
def probes(kind,n,sub):
    # Preserve the archived mask. Intervening points use a separate dense CDF.
    t=(np.arange(n)+.5)/n
    result=np.empty((n,n,n,3,sub-1),np.float32)
    for k in range(1,sub):
        v=raw(kind,(t+k/(n*sub))[:,None,None],t[None,:,None],t[None,None,:])
        a=np.searchsorted(reference(kind),v)/1e6
        for axis in range(3):
            result[:,:,:,axis,k-1]=a.swapaxes(0,axis)
    return result

@njit
def edges(mask,noise,cutoff,offset,table):
    w,_,depth=mask.shape
    n=table.shape[0]
    sub=table.shape[4]+1
    links=np.zeros(mask.shape,np.uint8)
    for i in range(w):
        for j in range(w):
            for k in range(depth):
                if not mask[i,j,k]: continue
                for axis in range(3):
                    x=(i+int(axis==0))%w
                    y=(j+int(axis==1))%w
                    z=k+int(axis==2)
                    if z>=depth or not mask[x,y,z]: continue
                    a=noise[i,j,k]
                    b=noise[x,y,z]
                    ok=True
                    for h in range(1,sub):
                        if table[i%n,j%n,(k+offset)%n,axis,h-1]>=cutoff+.09*(a+(b-a)*h/sub):
                            ok=False
                            break
                    if ok: links[i,j,k]|=1<<axis
    return links

@njit
def flood(mask,links,start):
    w,_,d=mask.shape
    marked=np.zeros(mask.shape,np.bool_)
    queue=np.empty(mask.size,np.int32)
    tail=0
    for i in range(w):
        for j in range(w):
            if mask[i,j,start]:
                marked[i,j,start]=True
                queue[tail]=(i*w+j)*d+start
                tail+=1
    head=0
    while head<tail:
        p=queue[head]
        head+=1
        i,j,k=p//(w*d),p//d%w,p%d
        for h in range(6):
            dx=1 if h<3 else -1
            axis=h%3
            x=(i+dx*int(axis==0))%w
            y=(j+dx*int(axis==1))%w
            z=k+dx*int(axis==2)
            if z<0 or z>=d or marked[x,y,z]: continue
            edge=links[i,j,k] if h<3 else links[x,y,z]
            if edge&(1<<axis):
                marked[x,y,z]=True
                queue[tail]=(x*w+y)*d+z
                tail+=1
    return marked

def specimen(base,name,seed):
    n={'rounded':base,'fcc':round(1.6*base),'neovius':2*base}[name]
    off=round(n*(seed%8)/8)
    reps=8*base//n
    noise=fields(base,8,seed)[1]
    score=np.tile(np.take(ranks(name,n),(np.arange(6*base)+off)%n,axis=2),(reps,reps,1))
    score-=.09*noise
    k=round(.6*score.size)
    threshold=np.partition(score.ravel(),k)[k]
    return score<threshold,noise,threshold,off,n

def groove(bottom):
    # A through-going line across x. Excavation opens all bonds incident
    # on removed cells. A bottom-connected pore may touch floor or side.
    d=bottom.shape[-1]
    first=np.where(bottom.any(axis=1),bottom.argmax(axis=1),d)
    if first.min()==0: return np.zeros(len(first),int)
    return np.minimum(first,1+minimum_filter1d(first,3,mode='wrap'))

def trial(base,name,seed,subs):
    mask,noise,cut,off,n=specimen(base,name,seed)
    rows=[]
    for s in subs:
        links=edges(mask,noise,cut,off,probes(name,n,s))
        bottom=flood(mask,links,mask.shape[2]-1)
        wet=flood(mask,links,0)
        assert bottom[:,:,0].any()==wet[:,:,-1].any()
        access=wet.sum()/mask.sum()
        for axis in [0,1]:
            line=bottom.any(axis=axis)
            d=mask.shape[2]
            g=groove(line)
            for pos,dep in enumerate(g):
                rows.append((base,name,seed,s,axis,pos,dep,access))
        print(base,name,seed,s,round(wet.sum()/mask.sum(),4),flush=True)
    return rows

if __name__=='__main__':
    for base in [30,40]:
        result=[]
        for name in ['rounded','fcc','neovius']:
            for seed in range(8):
                result.extend(trial(base,name,seed,[1,2,4] if seed<2 else [4]))
        df=pd.DataFrame(result,columns=['base','kind','seed','sub','axis','position','depth','access'])
        df.to_csv(root/f'groove_{base}.csv',index=False)
        print(df.query('sub==4').groupby(['kind','seed']).depth.min(),flush=True)
