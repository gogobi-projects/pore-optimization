"""Bias discretization in favor of Neovius by giving it more silica."""
from volume import solve,pd,root
rows=[solve(kind,40,.597 if kind=='neovius' else .603) for kind in ['neovius','fcc','rounded']]
out=pd.DataFrame(rows)
assert out.porosity.iloc[0]<out.porosity.iloc[1:].min()
print(out[['kind','porosity','Emin','Ez']])
out.to_csv(root/'benchmark_bias.csv',index=False)
