"""Trilinear voxel elements on one octant of a reflection-symmetric periodic cell."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

root = Path(__file__).parent
corners = np.array(list(product([0,1],repeat=3)))
modes = np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,0],[0,1,1],[1,0,1]])
nu = .17
D = np.eye(6)/(2*(1+nu))
D[:3,:3] = (np.eye(3)+nu/(1-2*nu))/(1+nu)

def element(elastic):
    mat = D if elastic else np.eye(3)
    width = 24 if elastic else 8
    K,F = np.zeros((width,width)),np.zeros((width,len(mat)))
    signs = 2*corners-1
    for point in signs/np.sqrt(3):
        r = 1+point*signs
        g = (signs*np.roll(r,1,axis=1)*np.roll(r,2,axis=1)/4).T
        B = g
        if elastic:
            B = np.zeros((6,24))
            for i in range(3):
                j = (i+1)%3
                B[i,i::3] = g[i]
                B[3+i,i::3],B[3+i,j::3] = g[j],g[i]
        K += B.T@mat@B/8
        F += B.T@mat/8
    return K,F,mat

def effective(field,elastic,local=False):
    d = 3 if elastic else 1
    shape = np.array(field.shape)
    coords = np.indices(shape+1).reshape(3,-1).T
    boundary = (coords==0)|(coords==shape)
    nodes = np.ravel_multi_index((np.argwhere(field>0)[:,None,:]+corners).transpose(2,0,1),shape+1)
    ids = (nodes[:,:,None]*d+np.arange(d)).reshape(len(nodes),-1)
    K,F,mat = element(elastic)
    w = field[field>0]
    row,col = np.broadcast_arrays(ids[:,:,None],ids[:,None,:])
    A = coo_matrix(((w[:,None,None]*K).ravel(),(row.ravel(),col.ravel())),
                   shape=(d*len(coords),)*2).tocsc()
    rhs = np.zeros((A.shape[0],len(mat)))
    np.add.at(rhs,ids,w[:,None,None]*F)
    C = np.zeros_like(mat)
    if local: correction=np.zeros_like(rhs)
    # Odd components vanish on both mirror planes. Others have natural conditions.
    groups = [[0,1,2],[3],[4],[5]] if elastic else [[0],[1],[2]]
    for group in groups:
        parity = modes[group[0]] if (not elastic or group[0]>=3) else np.zeros(3,int)
        flip = np.eye(3,dtype=int) if elastic else np.zeros((1,3),int)
        fixed = (boundary.astype(int)@(flip^parity).T)>0
        free = ~fixed.ravel() & (A.diagonal()>0)
        f = rhs[free][:,group]
        u = splu(A[free][:,free]).solve(f)
        if local: correction[np.ix_(free,group)]=-u
        C[np.ix_(group,group)] = mat[np.ix_(group,group)]*field.mean()-f.T@u/field.size
    np.testing.assert_allclose(C,C.T,atol=1e-8)
    assert np.linalg.eigvalsh(C).min()>0
    if local:
        assert elastic
        gradients=np.zeros((6,24))
        for i in range(3):
            j=(i+1)%3
            gradients[i,i::3]=(2*corners[:,i]-1)/4
            gradients[3+i,i::3]=(2*corners[:,j]-1)/4
            gradients[3+i,j::3]=(2*corners[:,i]-1)/4
        return C,w[:,None,None]*(D@(np.eye(6)+gradients@correction[ids]))
    return C

def pore(kind,n,fraction=.65):
    if kind in ('square','triangle'):
        h = 2*round(n*np.sqrt(3)/4) if kind=='triangle' else n
        x,y = np.indices((n//2,h if kind=='triangle' else h//2))+.5
        score = x*x+y*y
        if kind=='triangle':
            score = np.minimum(score,(n/2-x)**2+(h-y)**2)
        score = score[:,:,None]
    else:
        x,y,z = (np.indices((n//2,)*3)+.5)/n
        if kind=='fcc':
            score=np.minimum.reduce([x*x+y*y+z*z,
                x*x+(.5-y)**2+(.5-z)**2,
                (.5-x)**2+y*y+(.5-z)**2,
                (.5-x)**2+(.5-y)**2+z*z])
        elif kind=='rounded':
            score=x**4+y**4+z**4
        elif kind=='cross':
            score = np.minimum.reduce([x*x+y*y,y*y+z*z,z*z+x*x])
        elif kind in ('sheet','iwp','neovius'):
            a,b,c = [np.cos(2*np.pi*r) for r in (x,y,z)]
            surface = {'sheet':a+b+c, 'iwp':2*(a*b+b*c+c*a)-2*(a*a+b*b+c*c)+3,
                       'neovius':3*(a+b+c)+4*a*b*c}[kind]
            score = -np.abs(surface)
        elif kind=='primitive':
            score = -np.round(sum(np.cos(2*np.pi*r) for r in [x,y,z]),10)
        else:
            raise ValueError(kind)
    target = round(fraction*score.size)
    if kind in ('square','triangle'):
        result = np.zeros_like(score,bool)
        result.flat[np.argsort(score.ravel(),kind="stable")[:target]] = True
        return result
    # Keep complete equal-distance shells to preserve cubic symmetry.
    levels,counts = np.unique(np.round(score,10),return_counts=True)
    return np.round(score,10)<=levels[np.argmin(abs(np.cumsum(counts)-target))]

def directions(S):
    # Squared direction cosines lie on a simplex. Compliance is quadratic.
    H = S[:3,:3].copy()
    for k,(i,j) in enumerate([(0,1),(1,2),(0,2)]):
        H[i,j] += S[k+3,k+3]/2
        H[j,i] = H[i,j]
    candidates = []
    for mask in modes.tolist()+[[1,1,1]]:
        j = np.flatnonzero(mask)
        M = H[np.ix_(j,j)]
        system = np.block([[M,np.ones((len(j),1))],[np.ones((1,len(j))),np.zeros((1,1))]])
        q = np.linalg.lstsq(system,np.r_[np.zeros(len(j)),1],rcond=None)[0][:-1]
        if q.min()>=-1e-8 and abs(q.sum()-1)<1e-7:
            v = np.zeros(3)
            v[j] = np.maximum(q,0)
            candidates.append((1/(v@H@v),np.sqrt(v)))
    return min(candidates,key=lambda a:a[0]),max(t[0] for t in candidates)

def solve(kind,n,fraction=.65):
    void = pore(kind,n,fraction)
    C = effective((~void).astype(float),True)
    S = np.linalg.inv(C)
    eps = effective(np.where(void,1.,1.46**2),False)
    (low,direction),high = directions(S)
    if kind in ('square','triangle'):
        np.testing.assert_allclose(1/S[2,2],1-void.mean(),atol=1e-8)
        np.testing.assert_allclose(eps[2,2],void.mean()+1.46**2*(1-void.mean()),atol=1e-8)
    else:
        assert np.ptp(np.diag(S)[:3])<1e-6 and np.ptp(np.diag(eps))<1e-7
    return dict(kind=kind,n=n,porosity=void.mean(),Emin=low,Emax=high,Ex=1/S[0,0],Ez=1/S[2,2],
                Gxy=1/S[3,3],Gyz=1/S[4,4],Gxz=1/S[5,5],nx=np.sqrt(eps[0,0]),
                ny=np.sqrt(eps[1,1]),nz=np.sqrt(eps[2,2]),weak_z=direction[2])

if __name__=='__main__':
    full = np.ones((3,4,5))
    np.testing.assert_allclose(effective(full,True),D,atol=1e-10)
    np.testing.assert_allclose(directions(np.linalg.inv(D))[0][0],1)
    full[0] = 2
    np.testing.assert_allclose(effective(full,False),np.diag([1.2,4/3,4/3]),atol=1e-10)
    rows = []
    for kind in ['square','triangle','cross','primitive','sheet','iwp','neovius']:
        for n in ([40,60,80] if kind in ('square','triangle') else [20,30,40]):
            row = solve(kind,n)
            rows.append(row)
            print(kind,n,row['porosity'],row['Emin'],row['Ez'],row['nx'],flush=True)
    pd.DataFrame(rows).to_csv(root/'volume.csv',index=False)
