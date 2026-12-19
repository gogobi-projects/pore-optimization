"""Combined compression and shear. Elastic screening, no fracture or wear law."""
from stress import stress, principal, np, pd, root, pore

def run():
    old=pd.read_csv(root/'stress.csv').set_index(['kind','grid','load'])
    rows=[]
    for n in [32,40,48]:
        for kind in ['rounded','fcc','neovius']:
            T,_=stress(~pore(kind,n,.60))
            for ratio in [0,.15,.3,.45,.6,.75,1,1.5,2]:
                for deg in [0,15,30,45,90]:
                    a=np.deg2rad(deg)
                    v=np.array([0,0,-1,0,ratio*np.sin(a),ratio*np.cos(a)])
                    q=np.quantile(principal(T,v),[.95,.99,.999])
                    assert q[1]>0
                    if ratio in [0,.3] and deg==0:
                        key='compression' if ratio==0 else 'combined'
                        np.testing.assert_allclose(q,old.loc[(kind,n,key)].to_numpy(),rtol=1e-7)
                        np.testing.assert_allclose(principal(T,2*v),2*principal(T,v),atol=1e-9)
                    rows.append([kind,n,ratio,deg,*q,1/q[1]])
            print(n,kind,flush=True)
    df=pd.DataFrame(rows,columns=['kind','grid','ratio','degrees','p95','p99','p999','normal_scale'])
    for _,g in df.groupby(['kind','grid','ratio']):
        np.testing.assert_allclose(g.p99.iloc[0],g.p99.iloc[-1],rtol=1e-7)
    df.to_csv(root/'loading.csv',index=False)
    print(df.query('grid==48 and degrees in [0,45]').pivot(index=['ratio','degrees'],columns='kind',values='p99').round(3))
if __name__=='__main__':
    run()
