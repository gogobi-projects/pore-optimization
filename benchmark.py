"""Dry matched-volume reference structures. Channel optics use both principal planes."""
from volume import solve,root,np,pd
from margin import wl,spec,R

def reflect(r,angle):
    s=np.sin(np.deg2rad(angle))
    a,g=np.sqrt(1-s*s),np.sqrt(1.52**2-s*s)
    T=0.
    for x,y in [(r['nx'],r['ny']),(r['ny'],r['nx'])]:
        zs=np.sqrt(y*y-s*s)
        zp=x*np.sqrt(1-(s/r['nz'])**2)
        for k,u,v,w in [(zs,a,zs,g),(zp,1/a,x*x/zp,1.52**2/g)]:
            t=(u-v)/(u+v)
            phase=(v-w)/(v+w)*np.exp(4j*np.pi*k*150/wl)
            T+=abs((t+phase)/(1+t*phase))**2/4
    return 100*np.trapezoid(T*spec.to_numpy(),wl)/np.trapezoid(spec.to_numpy(),wl)

if __name__=='__main__':
    rows=[]
    for n in [32,40,48]:
        for name in ['triangle','fcc','rounded','neovius']:
            r=solve(name,n*2 if name=='triangle' else n,.6)
            for a in [0,60]:
                r[f'R{a}']=reflect(r,a)
                if name!='triangle':
                    np.testing.assert_allclose(r[f'R{a}'],R(r['nx'],150,a),atol=1e-8)
            print(name,r['n'],r['porosity'],r['Emin'],r['Ez'],r['R0'],r['R60'],flush=True)
            rows.append(r)
    pd.DataFrame(rows).to_csv(root/'benchmark.csv',index=False)
