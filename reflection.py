"""Dry, lossless air/film/glass reflectance. Both principal incidence planes."""
import pvlib
from volume import np,pd,root

spec = pvlib.spectrum.get_reference_spectra().loc[400:1100,'global']
wl = spec.index.to_numpy()
def response(nx,ny,nz,d,angle):
    s = np.sin(np.deg2rad(angle))
    z0,zg = np.sqrt(1-s*s),np.sqrt(1.52**2-s*s)
    result = []
    for x,y in [(nx,ny),(ny,nx)]:
        zs,zp = np.sqrt(y*y-s*s),x*np.sqrt(1-(s/nz)**2)
        for k,a,b,c in [(zs,z0,zs,zg),(zp,1/z0,x*x/zp,1.52**2/zg)]:
            r,t = (a-b)/(a+b),(b-c)/(b+c)
            phase = np.exp(4j*np.pi*d*k/wl)
            result.append(np.abs((r+t*phase)/(1+r*t*phase))**2)
    return 100*np.trapezoid(spec.to_numpy()*np.mean(result,axis=0),wl)/np.trapezoid(spec.to_numpy(),wl)

np.testing.assert_allclose(response(1.1,1.2,1.3,0,0),100*(.52/2.52)**2)
for angle in (0,30,60,75):
    np.testing.assert_allclose(response(1.52,1.52,1.52,150,angle),response(1,1,1,0,angle))
raw = pd.read_csv(root/'volume.csv')
more = pd.read_csv(root/'adjusted.csv')
data = pd.concat([raw,more[more.porosity<.66],more[more.porosity>.66].assign(kind=lambda x:x.kind+'_adjusted')])
data = data.sort_values('n').groupby('kind').tail(1).copy()
for angle in range(0,76,5):
    data[f'R{angle}'] = [response(x.nx,x.ny,x.nz,150,angle) for x in data.itertuples()]
data.to_csv(root/'reflection.csv',index=False)
print(data[['kind','porosity','Emin','Ez','nx','nz','R0','R45','R60','R75']].to_string(index=False))
