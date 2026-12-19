"""Match the volume of a large Neovius cavity and test a common-pitch control."""
from size_match import ranks,fields,metrics,np,pd,root,cavities
from scipy.ndimage import zoom

def run(base,count):
    rows=[]
    pitch=round(base*2**(1/3)/2)*2
    sizes=cavities('neovius',pitch)
    print(base,pitch,len(sizes),sizes.max()/(.6*base**3),flush=True)
    for seed in range(count):
        noise=fields(base,8,seed)[1]
        jobs=[('neovius',pitch,6,'large')]
        if base==30:
            jobs.extend([(k,base,8,'equal_pitch') for k in ['neovius','fcc']])
        for name,n,reps,mode in jobs:
            cell=ranks(name,n)
            off=round(n*(seed%8)/8)
            score=np.tile(np.take(cell,(np.arange(6*base)+off)%n,axis=2),(reps,reps,1))
            if n==base:
                error=noise
            else:
                ratio=n*reps/(8*base)
                error=zoom(noise,(ratio,ratio,1),order=1,mode='grid-wrap',grid_mode=True)
                error/=error.std()
            initial=score<.6
            for amp in [0,.09]:
                if amp:
                    v=score-amp*error
                    k=round(.6*v.size)
                    a=v<np.partition(v.ravel(),k)[k]
                    del v
                else:
                    a=initial
                access,glass=metrics(a)
                rows.append([mode,base,n,name,seed,amp,a.mean(),(a!=initial).mean(),access,glass,glass>0])
            del score,a,initial,error
        print(seed,flush=True)
    d=pd.DataFrame(rows,columns=['mode','base','pitch','kind','seed','rms','porosity','changed','access','glass','path'])
    print(d.groupby(['mode','base','kind','rms']).agg(access=('access','mean'),paths=('path','sum'),changed=('changed','mean')))
    d.to_csv(root/f'major_{base}.csv',index=False)
if __name__=='__main__':
    run(30,16)
    run(40,8)
