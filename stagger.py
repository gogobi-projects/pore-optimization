"""Paired 2x2 periodic arrays. Same rasterized pore in every position."""
from cells import geometry, homogenize, np, pd, Path
from concurrent.futures import ProcessPoolExecutor
root = Path(__file__).parent

def layout(n,shift,seed):
    tile = geometry(n,2).astype(bool)
    mask = np.zeros((2*n,2*n),bool)
    steps = np.zeros((4,2),int) if seed<0 else np.random.default_rng(seed).integers(-2,3,(4,2))
    y,x = np.where(tile)
    for i,(dy,dx) in enumerate(steps):
        r,c = divmod(i,2)
        mask[(y+r*n+dy)%(2*n),(x+c*n+r*shift+dx)%(2*n)] = True
    assert mask.sum()==4*tile.sum()
    return mask

def run(args):
    n,shift,seed = args
    mask = layout(*args)
    C,local = homogenize(np.where(mask,1e-6,1.),True,local=True)
    S = np.linalg.inv(C)
    eps = homogenize(np.where(mask,1.,1.46**2),False)
    indices = np.sqrt(np.linalg.eigvalsh(eps))
    a = np.deg2rad(np.arange(180))
    t = np.stack([np.cos(a)**2,np.sin(a)**2,np.sin(a)*np.cos(a)])
    E = 1/np.sum(t*(S@t),axis=0)
    # 99th spatial percentile of tensile principal stress per unit nominal tension.
    solid = local[~mask.ravel()]@S
    q = []
    for load in t.T[::5]:
        xx,yy,xy = (solid@load).T
        q.append(np.quantile((xx+yy)/2+np.hypot((xx-yy)/2,xy),.99))
    if seed==-1 and shift==0:
        ref = pd.read_csv(root/"cells.csv").query("grid==@n and exponent==2 and void_ratio==1e-6").iloc[0]
        np.testing.assert_allclose(E.min(),ref.E_min,rtol=1e-6)
    return dict(grid=n,shift=shift/n,seed=seed,porosity=mask.mean(),E_min=E.min(),
                E_max=E.max(),E_x=E[0],G_xy=1/S[2,2],n_lo=indices[0],n_hi=indices[1],
                stress99=max(q),stress_angle=np.argmax(q)*5)

if __name__=="__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        cases = [(n,s,-1) for n in (40,60,80) for s in (0,n//2)]
        raw = pd.DataFrame(pool.map(run,cases))
        print(raw.to_string(index=False),flush=True)
        raw.to_csv(root/"aligned.csv",index=False)
        base,alt = raw.iloc[::2],raw.iloc[1::2]
        if ((alt.E_min.values/base.E_min.values)[-2:]>1.1).all() and np.max(abs(alt[['n_lo','n_hi']].values-base[['n_lo','n_hi']].values))<.005:
            jitter = pd.DataFrame(pool.map(run,[(60,s,k) for k in range(10) for s in (0,30)]))
            jitter.to_csv(root/"disorder.csv",index=False)
            print(jitter.groupby("shift").mean())
