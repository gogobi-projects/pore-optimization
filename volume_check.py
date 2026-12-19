"""Full periodic cross-check without mirror constraints or imposed tensor zeros."""
from volume import np, coo_matrix, splu, element, corners, effective, pore, directions, root, pd

def full_periodic(field,elastic):
    shape = np.array(field.shape)
    d = 3 if elastic else 1
    ids = np.ravel_multi_index(((np.argwhere(field>0)[:,None,:]+corners)%shape).transpose(2,0,1),shape)
    ids = (d*ids[:,:,None]+np.arange(d)).reshape(len(ids),-1)
    K,F,D = element(elastic)
    w = field[field>0]
    i,j = np.broadcast_arrays(ids[:,:,None],ids[:,None,:])
    A = coo_matrix(((w[:,None,None]*K).ravel(),(i.ravel(),j.ravel())),shape=(d*field.size,)*2).tocsc()
    b = np.zeros((A.shape[0],len(D)))
    np.add.at(b,ids,w[:,None,None]*F)
    keep = np.flatnonzero(A.diagonal()>0)[d:]
    return D*w.sum()/field.size-b[keep].T@splu(A[keep][:,keep]).solve(b[keep])/field.size

for kind in ['cross','primitive','sheet','neovius','iwp','fcc','rounded']:
    mask = pore(kind,12,.60 if kind in ('fcc','rounded') else .65)
    for elastic in [True,False]:
        a = np.where(mask,0.,1.) if elastic else np.where(mask,1.,1.46**2)
        b = a
        for axis in range(3):
            b = np.concatenate([b,np.flip(b,axis)],axis)
        C = full_periodic(b,elastic)
        np.testing.assert_allclose(C,effective(a,elastic),atol=1e-8,rtol=0)
        if elastic:
            S = np.linalg.inv(C)
            (lo,_),hi = directions(S)
            xyz = np.random.default_rng(42).normal(size=(3,50000))
            x,y,z = xyz/np.linalg.norm(xyz,axis=0)
            v = np.stack([x*x,y*y,z*z,x*y,y*z,x*z])
            E = 1/np.sum(v*(S@v),axis=0)
            np.testing.assert_allclose([lo,hi],[E.min(),E.max()],rtol=.001)
    print(kind,'periodic and angular checks passed')
# Check channel dielectric against the original independent 2D assembly.
from cells import homogenize
for kind in ['square','triangle']:
    a = np.where(pore(kind,60),1.,1.46**2)
    b = a[:,:,0]
    for axis in range(2):
        b = np.concatenate([b,np.flip(b,axis)],axis)
    np.testing.assert_allclose(homogenize(b.T,False),effective(a,False)[:2,:2],atol=1e-8)
    print(kind,'2D dielectric check passed')
