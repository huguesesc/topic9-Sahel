"""PAP descriptive summaries derived solely from this implementation's event counts."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
from scipy import stats
from replicate import HERE,write,SEED,signed

def run(out):
    unit=pd.read_csv(out/'unit_payouts.csv');co=pd.read_csv(out/'pool.csv')
    obs=pd.read_csv(out/'enso_observed.csv');cs=pd.read_csv(out/'enso_country_counts.csv').query("record=='C' and start in [1981,2041]")
    rows=[]
    for c in obs[obs.gate].country:
        for s in ('ssp245','ssp585'):
            panel=cs.query('country==@c and scenario==@s');groups={k:v.set_index('model').sort_index() for k,v in panel.groupby('start')}
            a,b=groups[1981],groups[2041];assert a.index.equals(b.index) and len(a)==15
            ix=np.random.default_rng(SEED).integers(0,len(a),size=(2000,len(a)))
            for tag in ('el','not'):
                k,n='k_'+tag,'n_'+tag
                p0=a[k].sum()/a[n].sum();f=b[k].sum()/b[n].sum()
                def boot(d):
                    return d[k].to_numpy()[ix].sum(axis=1)/d[n].to_numpy()[ix].sum(axis=1)
                with np.errstate(divide='ignore',invalid='ignore'):
                    ratios=boot(b)/boot(a)
                rows.append(dict(country=c,scenario=s,state=tag,p0=p0,f=f,EPR=f/p0,lo90=np.nanquantile(ratios,.05),hi90=np.nanquantile(ratios,.95)))
    write(out,'gated_enso_pricing',rows)
    rows=[]
    for (s,t),g in co.query("record=='C'").groupby(['scenario','trigger']):
        baseline=2015 if t=='expanding' else 1981
        a=g[g.start==baseline].set_index('model').sort_index();b=g[g.start==2041].set_index('model').sort_index();assert a.index.equals(b.index)
        for k in ['p1','p2','p3','VR']:
            delta=b[k]-a[k]
            rows.append(dict(scenario=s,trigger=t,metric=k,baseline_start=baseline,median_base=a[k].median(),median_future=b[k].median(),median_change=delta.median(),intermodel_lo=delta.quantile(.05),intermodel_hi=delta.quantile(.95),p_descriptive=signed(delta)))
    write(out,'pool_changes',rows)
    rows=[];fid=pd.read_csv(out/'enso_pool.csv');reference=fid.query("record=='I' and trigger=='absolute'").iloc[0]
    dobs=reference.D
    obs_p=stats.fisher_exact([[reference.k_el,reference.n_el-reference.k_el],[reference.k_other,reference.n_other-reference.k_other]]).pvalue
    for (record,t),g in fid.query("record in ['C','LE'] and scenario=='ssp245' and start==1981").groupby(['record','trigger']):
        pooled=g.k_el.sum()/g.n_el.sum()-g.k_other.sum()/g.n_other.sum()
        rows.append(dict(record=record,trigger=t,n=len(g),D_obs=dobs,obs_fisher=obs_p,median_D=g.D.median(),above_zero=(g.D>0).sum(),atleast_obs=(g.D>=dobs).sum(),pooled_D=pooled,fidelity_flag=(g.D.gt(0).sum()<len(g)/2 and g.D.median()<dobs/2)))
    write(out,'enso_pool_fidelity',rows)
    rows=[]
    for _,g in unit.query("record=='I' or (record=='C' and start==2041)").iterrows():
        for s in [.26,.29,1]:
            rows.append(dict(record=g.record,country=g.country,R=g.R,scenario=g.scenario,trigger=g.trigger,model=g.model,start=g.start,end=g.end,s=s,increment=g.delta,sovereign=s*g.delta,donor=(1-s)*g.delta))
    write(out,'incidence',rows)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,default=HERE/'results');run(p.parse_args().output)
