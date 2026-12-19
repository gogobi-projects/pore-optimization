"""New continuous perturbations for the porosity comparison at RMS 0.12."""
from rough import trial,pd,root
if __name__=='__main__':
    rows=[]
    for seed in range(24,32):
        rows.extend(trial((120,2,seed,[.12],[.60,.625,.65])))
        print(seed,flush=True)
    out=pd.DataFrame(rows,columns=['grid','side','seed','cut','target','rms','threshold','void','access','glass','path'])
    out.to_csv(root/'rough_holdout.csv',index=False)
    print(out.groupby('target').agg(mean=('access','mean'),worst=('access','max'),paths=('path','sum')))
