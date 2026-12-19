from connectivity import np,pd,pore,winding,root
rows=[]
for n in [60,80,100,120,160,200]:
    t=np.cos((np.arange(n//2)+.5)*2*np.pi/n)
    a,b,c=t[:,None,None],t[None,:,None],t[None,None,:]
    f=np.abs(3*(a+b+c)+4*a*b*c)
    for p in [.65,.675]:
        m=pore('neovius',n,p)
        level=f[m].min()
        for j in range(3):
            m=np.concatenate([m,np.flip(m,j)],axis=j)
        rows.append([n,p,m.mean(),level,np.mean(f>.75),winding(m)])
df=pd.DataFrame(rows,columns=['grid','target','actual','edge','fraction_above_saddle','air_ranks'])
print(df.to_string(index=False))
df.to_csv(root/'neck.csv',index=False)
