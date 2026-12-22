"""Post-freeze confirmation of primary ENSO-fidelity sign rule under the PAP's detrend-first order."""
from replicate import *
out=HERE/'comparison'; raw=ROOT/'data/raw'; G=shapes(raw);cache={};rows=[]
for path in sorted((raw/'cmip6').glob('*_historical.nc')):
    m=monthly(path,G,cache);m['a']=np.nan;h=m.query('1981<=year<=2014').copy()
    h['a']=signal.detrend(h.ts.to_numpy());h['a']-=h.groupby('month').a.transform('mean')
    el=h.query('7<=month<=9').groupby('year').a.mean().to_numpy()>=.5
    v=m.query('7<=month<=9').groupby('year')[C].mean();y=v.index.to_numpy()
    for kind in ['absolute','rolling']:
        a=np.stack([ev(y,v[[c]].to_numpy(),r,kind,(1981,2014),1983)[0][(y>=1981)&(y<=2014),0] for c,r in CELLS[:3]],axis=1)
        hit=a.sum(axis=1)>=2;rows.append(dict(model=path.name.removesuffix('_historical.nc'),trigger=kind,D=hit[el].mean()-hit[~el].mean(),n_el=int(el.sum()),k_el=int(hit[el].sum()),n_other=int((~el).sum()),k_other=int(hit[~el].sum())))
z=write(out,'enso_fidelity_order',rows)
print(z.groupby('trigger').D.agg(['median',lambda x:(x>0).sum()]))
