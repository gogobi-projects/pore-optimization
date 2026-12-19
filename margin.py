"""Ideal cells only, using the same optical assumptions as reflection.py."""
from volume import solve,root,pd,np
import pvlib
spec=pvlib.spectrum.get_reference_spectra().loc[400:1100,'global']
wl=spec.index.to_numpy()
def R(n,d,theta):
    s=np.sin(np.deg2rad(theta))
    a,b,c=np.sqrt(np.array([1,n*n,1.52**2])-s*s)
    phase=np.exp(4j*np.pi*b*d/wl)
    intensity=0.
    for x,y,z in [(a,b,c),(1/a,n*n/b,1.52**2/c)]:
        r,t=(x-y)/(x+y),(y-z)/(y+z)
        intensity+=abs((r+t*phase)/(1+r*t*phase))**2/2
    return 100*np.trapezoid(intensity*spec.to_numpy(),wl)/np.trapezoid(spec.to_numpy(),wl)

if __name__=='__main__':
    rows=[]
    for grid in [30,40]:
        for p in [.60,.625,.65]:
            r=solve('neovius',grid,p)
            r['target']=p
            for a in (0,60):
                for d in (120,150,180):
                    r[f'R{a}_{d}']=R(r['nx'],d,a)
            rows.append(r)
            print(grid,p,r['Emin'],r['Ez'],r['nx'],r['R0_150'],r['R60_150'],flush=True)
    prev=pd.read_csv(root/'reflection.csv').set_index('kind').loc['neovius']
    for a in (0,60):
        np.testing.assert_allclose(R(prev.nx,150,a),prev[f'R{a}'],atol=1e-10)
    pd.DataFrame(rows).to_csv(root/'margin.csv',index=False)
