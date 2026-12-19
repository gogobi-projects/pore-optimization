from volume import solve, pd, root
rows = []
for kind in ['neovius','iwp']:
    for n in [30,40,50]:
        for fraction in ([.675] if n<50 else [.65,.675]):
            r=solve(kind,n,fraction)
            print(kind,n,r['porosity'],r['Emin'],r['nx'],flush=True)
            rows.append(r)
pd.DataFrame(rows).to_csv(root/'adjusted.csv',index=False)
