"""Periodic square cells. Q4 plane stress elasticity and quasistatic permittivity."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
import pandas as pd
from pathlib import Path

def geometry(n,p):
    i,j = np.indices((n//2,n//2))
    metric = (i+.5)**p+(j+.5)**p
    q = np.zeros_like(metric)
    q.flat[np.argsort(metric.ravel(),kind='stable')[:round(.65*q.size)]]=1
    return np.block([[np.rot90(q,2),np.rot90(q,1)],[np.rot90(q,3),q]])

def homogenize(field,elastic,local=False):
    count = field.size
    v = np.arange(count).reshape(field.shape)
    nodes = np.stack([v,np.roll(v,-1,1),np.roll(v,(-1,-1),(0,1)),np.roll(v,-1,0)],-1).reshape(-1,4)
    d = 2 if elastic else 1
    ids = (nodes[:,:,None]*d+np.arange(d)).reshape(count,-1)
    nu = .17
    D = np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]])/(1-nu**2) if elastic else np.eye(2)
    K = np.zeros((4*d,4*d))
    F = np.zeros((4*d,len(D)))
    gradients = []
    for a,b in np.array([[-1,-1],[1,-1],[1,1],[-1,1]])/np.sqrt(3):
        x = np.array([b-1,1-b,1+b,-1-b])/2
        y = np.array([a-1,-1-a,1+a,1-a])/2
        if elastic:
            B = np.zeros((3,8))
            B[0,::2],B[1,1::2],B[2,::2],B[2,1::2] = x,y,y,x
        else:
            B = np.stack([x,y])
        gradients.append(B)
        K += B.T@D@B/4
        F += B.T@D/4
    row,col = np.broadcast_arrays(ids[:,:,None],ids[:,None,:])
    A = coo_matrix(((field.ravel()[:,None,None]*K).ravel(),(row.ravel(),col.ravel())),
                   shape=(d*count,)*2).tocsc()
    rhs = np.zeros((d*count,len(D)))
    np.add.at(rhs,ids,field.ravel()[:,None,None]*F)
    # Pin one periodic node to remove rigid translation.
    f = rhs[d:]
    u = splu(A[d:,d:]).solve(f)
    C = D*field.mean()-f.T@u/count
    assert np.linalg.eigvalsh(C).min()>0
    np.testing.assert_allclose(C,C.T,atol=1e-9)
    if local:
        # Average strain over each cell under each macroscopic unit strain.
        fluct = np.vstack([np.zeros((d,len(D))),-u])
        strain = np.eye(len(D)) + np.mean(gradients,axis=0) @ fluct[ids]
        stress = field.ravel()[:,None,None]*(D @ strain)
        np.testing.assert_allclose(stress.mean(axis=0),C,atol=1e-8)
        return C,stress
    return C

def study():
    for elastic in [True,False]:
        C = homogenize(np.ones((8,8)),elastic)
        np.testing.assert_allclose(np.linalg.inv(C)[0,0],1)
    stripes = np.ones((8,8))
    stripes[:4] = 2
    np.testing.assert_allclose(homogenize(stripes,False),np.diag([1.5,4/3]),atol=1e-10)
    rows = []
    for n in (40,60,80):
        for p in (2,3,4,8):
            mask = geometry(n,p)
            eps = homogenize(np.where(mask,1.,1.46**2),False)
            np.testing.assert_allclose(eps,np.eye(2)*eps.mean(axis=0).sum(),atol=1e-8)
            for soft in ([1e-6,1e-8] if n==80 else [1e-6]):
                S = np.linalg.inv(homogenize(np.where(mask,soft,1.),True))
                a = np.arange(180)*np.pi/180
                t = np.stack([np.cos(a)**2,np.sin(a)**2,np.sin(a)*np.cos(a)])
                E = 1/np.sum(t*(S@t),axis=0)
                rows.append([n,p,mask.mean(),soft,np.sqrt(eps[0,0]),E[0],E.min(),E.max(),1/S[2,2]])
    df = pd.DataFrame(rows,columns=['grid','exponent','porosity','void_ratio','index','E_x','E_min','E_max','G_xy'])
    print(df.to_string(index=False))
    df.to_csv(Path(__file__).with_name("cells.csv"),index=False)

if __name__=='__main__':
    study()
