"""Ideal reversible CV at a recessed strip. Lengths in um, time in seconds."""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import factorized
from scipy.special import expit
root=Path(__file__).parent
F=96485.33212
VT=8.314462618*298.15/F
C=.5 # mol/m^3
rate=.020
length=1000
area=np.pi*1500**2

def layers(step,ratio,limit):
    return step*ratio**np.arange(int(np.ceil(np.log1p(limit*(ratio-1)/step)/np.log(ratio))))

def run(width,depth=.15,D=780,level=1,limit=1800):
    # Half of a symmetric strip. Bare planar reference uses a single lateral cell.
    planar=width is None
    if planar:
        depth=0.
        nx=1
        dx=np.ones(1)
        h=.01
    else:
        nx=6*level
        inside=np.geomspace(1,1/6,nx)
        inside*=width/(2*inside.sum())
        h=inside[-1]
        dx=np.r_[inside,layers(h,1+.28/level,limit)]
    nz=4*level if depth else 0
    dz=np.r_[np.full(nz,depth/max(nz,1)),layers(min(h,.02),1+.28/level,limit)]
    keep=np.ones((len(dx),len(dz)),bool)
    keep[nx:,:nz]=False
    ids=np.full(keep.shape,-1,int)
    ids[keep]=np.arange(keep.sum())
    mass=(dx[:,None]*dz)[keep]
    edges=[]
    for axis,d,face in [(0,dx,dz),(1,dz,dx)]:
        ij=np.moveaxis(ids,axis,0)
        ok=(ij[1:]>=0)&(ij[:-1]>=0)
        g=(D*face[None,:]/((d[1:]+d[:-1])[:,None]/2))[ok]
        edges.append((ij[:-1][ok],ij[1:][ok],g))
    i,j,g=map(np.concatenate,zip(*edges))
    A=coo_matrix((np.r_[g,g,-g,-g],(np.r_[i,j,i,j],np.r_[i,j,j,i])),shape=(len(mass),)*2).tocsc()
    contact=ids[:nx,0]
    b=np.zeros_like(mass)
    b[contact]=D*dx[:nx]/(dz[0]/2)
    steps=160*level
    potential=np.linspace(-.20,.20,steps+1)
    waveform=np.r_[potential[1:],potential[-2::-1],potential[1:]]
    dt=.4/(rate*steps)
    transient=mass/dt
    solve=factorized(A+diags(transient+b,format='csc'))
    u=np.zeros_like(mass)
    flux=[]
    for target in expit(waveform/VT):
        u=solve(transient*u+b*target)
        flux.append(b[contact]@(target-u[contact]))
    # Insulating distant boundaries imply exact global mass balance.
    np.testing.assert_allclose(mass@u,dt*sum(flux),rtol=1e-5)
    factor=area if planar else 2*length
    current=np.asarray(flux)*F*C*factor*1e-9 # um^3/s to nA
    return waveform,current,steps

def study():
    data=[]
    for level,D,limit in [(1,780,1800),(2,780,1800),(1,500,1800),(1,1000,1800),(1,780,3600)]:
        E,I,n=run(None,D=D,level=level,limit=limit)
        peak=np.argmax(I[:n])
        analytic=.4463*F*C*area*np.sqrt(D*rate/VT)*1e-9
        assert abs(I[peak]/analytic-1)<.02 and abs(E[peak]-.0285)<.004
        idx=2*n+np.argmax(I[2*n:])
        print(level,D,limit,I[peak]/analytic,E[idx],I[idx],flush=True)
        for width in [.005,.05,.2,1,5,20]:
            for depth in [0,.15] if D==780 and limit==1800 else [.15]:
                _,J,_=run(width,depth,D,level,limit)
                data.append([level,D,limit,width,depth,E[idx],I[idx],J[idx],100*J[idx]/I[idx],100*width*length/area])
    df=pd.DataFrame(data,columns=['level','D_um2_s','domain_um','width_um','depth_um','Erel_V','bare_nA','slot_nA','signal_pct','area_pct'])
    print(df.query('level==2').round(5).to_string(index=False))
    df.to_csv(root/'slot.csv',index=False)
if __name__=='__main__':
    study()
