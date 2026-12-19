"""Face-connected components on a periodic grid and independent winding directions."""
from volume import np,pd,pore,root
from scipy.ndimage import label

def winding(mask):
    lab,num = label(mask)
    graph = {i:[] for i in range(1,num+1)}
    for j in range(3):
        pairs = np.stack([lab.take(0,axis=j).ravel(),lab.take(-1,axis=j).ravel()],axis=1)
        for a,b in np.unique(pairs,axis=0):
            if a*b:
                graph[a].append((b,-np.eye(3)[j]))
                graph[b].append((a,np.eye(3)[j]))
    seen = {}
    ranks = []
    for v in graph:
        if v in seen:
            continue
        seen[v]=np.zeros(3)
        stack=[v]
        loops = []
        while stack:
            k=stack.pop()
            for b,step in graph[k]:
                if b in seen:
                    loops.append(seen[k]+step-seen[b])
                else:
                    seen[b]=seen[k]+step
                    stack.append(b)
        ranks.append(int(np.linalg.matrix_rank(loops)) if loops else 0)
    return sorted(ranks)

assert winding(np.ones((4,4,4),bool))==[3]
m = np.zeros((4,4,4),bool)
m[1,1]=True
assert winding(m)==[1]
m[1,1,2]=False
assert winding(m)==[0]
rows=[]
for kind in ['cross','primitive','sheet','neovius','iwp']:
    for n in (30,40,50):
        for p in ([.65,.675] if kind in ('neovius','iwp') else [.65]):
            a=pore(kind,n,p)
            for j in range(3):
                a=np.concatenate([a,np.flip(a,j)],axis=j)
            rows.append([kind,n,p,winding(~a),winding(a)])
df = pd.DataFrame(rows,columns=['kind','n','target_void','solid_ranks','air_ranks'])
print(df.to_string(index=False))
df.to_csv(root/'connectivity.csv',index=False)
