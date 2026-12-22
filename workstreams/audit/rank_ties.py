"""Explain the historical ENSO Spearman discrepancy; no replacement estimates or new test."""
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

def main():
    root=Path(__file__).resolve().parents[2]
    noaa=pd.read_csv(root/'data/raw/enso/ersst5.nino.mth.91-20.ascii',sep=r'\s+')
    noaa.columns=['year','month','n12','a12','n3','a3','n4','a4','n34','a34']
    obs=noaa[noaa.month.isin([7,8,9])].groupby('year').a34.mean().loc[1981:2025]
    x=pd.read_csv(root/'data/partB_chirps_jas_aoi.csv',index_col=0)
    gold=pd.read_csv(root/'data/r2_enso_observed.csv').set_index('country')
    tied=obs.round(8)
    pairs=[tuple(g.index) for _,g in tied.groupby(tied) if len(g)>1]
    if not all(len(p)==2 for p in pairs):raise ValueError('unanticipated tied group')
    hits=[]
    for cfg in product((-1,0,1),repeat=len(pairs)):
        y=tied.copy()
        for (first,_),order in zip(pairs,cfg):y.loc[first]+=order*1e-10
        r,p=zip(*[spearmanr(y,x[c]) for c in gold.index])
        if np.allclose(r,gold.spearman,rtol=0,atol=.00005) and np.allclose(p,gold.spearman_p,rtol=0,atol=.00005):hits.append(cfg)
    print('pairs, direction of first vs second year recreating every published 4-digit Spearman r and p:',pairs,hits)
    assert len(hits)==1
if __name__=='__main__':main()
