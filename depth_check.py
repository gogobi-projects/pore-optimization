"""Check optical depth resolution, water placement and finite-slab access."""
from wet import np,pd,root,slab,index,reflection
from access import reach
from scipy.ndimage import binary_propagation

def run():
    rows=[]
    for cut in range(0,160,10):
        void=slab('neovius',160,.65,cut,6)
        water=reach(void)
        if cut in (0,40):
            start=np.zeros_like(void)
            start[:,:,0]=void[:,:,0]
            assert np.array_equal(water,binary_propagation(start,mask=void))
        for bins in [4,16,40]:
            v,w=[x.mean(axis=(0,1)).reshape(6*bins,-1).mean(axis=1) for x in [void,water]]
            for mode,p in [('surface',w),('spread',v*(w.mean()/v.mean()))]:
                np.testing.assert_allclose(p.mean(),w.mean())
                dry,wet=[index(v,q,'Bruggeman') for q in [0*w,p]]
                for a in [0,60]:
                    base=reflection(dry,150,a)
                    change=reflection(wet,150,a)-base
                    rows.append([cut/160,bins,mode,a,w.mean()/v.mean(),base,change])
    data=pd.DataFrame(rows,columns=['cut','bins','placement','angle','access','dry_R','change_pp'])
    data.to_csv(root/'depth_check.csv',index=False)
    print(data.groupby(['bins','placement','angle']).change_pp.agg(['min','mean','max']).round(4))
    results=pd.read_csv(root/'wet.csv')
    q=results.query("target==.65 and periods==6 and defect=='none' and fill==1")
    print(q.groupby(['kind','model','nm','angle']).change_pp.mean().round(4))
    a=pd.read_csv(root/'access.csv')
    print(a.query("kind=='neovius' and defect=='none'").groupby(['grid','periods','target']).accessible.mean())
if __name__=='__main__':
    run()
