"""Post-freeze only. Original tables read here, never by the blind reproduction."""
import numpy as np,pandas as pd
from replicate import HERE,ROOT
out=HERE/'comparison';out.mkdir(exist_ok=True)
def ours(name):return pd.read_csv(HERE/'results'/(name+'.csv'))
def ref(name):
 d=pd.read_csv(ROOT/'data'/(name+'.csv')).rename(columns={'ssp':'scenario'})
 if 'trigger' in d:d['trigger']=d.trigger.replace('percentile','rolling')
 if 'period' in d:d['start']=d.period.str[:4].astype(int)
 if 'scenario' in d:d['scenario']=d.scenario.replace('historical','ssp245')
 return d
S=[];F=[];K=[]
# Compare absolute, relative, exact, sign, or side-of-threshold. Both missing is a matched undefined pair.
def ck(name,a,b,keys,fields):
 b=b.copy();m=b.merge(a,on=keys,how='left',suffixes=('_ref','_new'),indicator=True,validate='one_to_one')
 if (m._merge!='both').any():raise AssertionError(f'{name}: missing references')
 for own,old,tol,mode in fields:
    xcol=old+'_ref' if old in a and old in b else old
    ycol=own+'_new' if own in a and own in b else own
    x=m[xcol].to_numpy(dtype=float);y=m[ycol].to_numpy(dtype=float)
    same=(np.isnan(x)&np.isnan(y))|((x==y)&~np.isfinite(x));valid=np.isfinite(x)&np.isfinite(y)
    if mode=='side':err=((x<.05)!=(y<.05)).astype(float)
    elif mode=='sign':err=(np.sign(x-1)!=np.sign(y-1)).astype(float)
    elif mode=='rel':err=np.abs(y-x)/np.where(np.abs(x)>1e-12,np.abs(x),1.)
    else:err=np.abs(y-x)
    bad=~(same|(valid&(err<=tol+1e-12)))
    S.append(dict(table=name,field=old,mode=mode,tolerance=tol,compared=len(m),failed=int(bad.sum()),both_undefined=int(same.sum()),max_error=np.nanmax(np.where(valid,err,np.nan)) if valid.any() else None))
    for i in np.where(bad)[0]:F.append(dict(table=name,field=old,key='|'.join(str(m.iloc[i][v]) for v in keys),archived=x[i],frozen=y[i],error=err[i]))
    # Preserve sub-tolerance differences above export rounding; don't present as failed tests.
    d=np.abs(y-x);diff=valid&(d>5.01e-5)
    for i in np.where(diff)[0]:K.append(dict(table=name,field=old,key='|'.join(str(m.iloc[i][v]) for v in keys),archived=x[i],frozen=y[i],abs_diff=d[i],outside_tolerance=bool(bad[i])))
def f(x,y=None,t=.005,mode='abs'):return (x,y or x,t,mode)
key=['scenario','model','start','country','R','trigger'];u=ours('unit_payouts')
for n,record in [('r2_cmip6_model_level','C'),('r3_per_model_spread','C'),('r4_cmip6_model_level_expanding','C'),('r3_le_member_level','LE'),('r4_le_member_level_expanding','LE')]:
 b=ref(n)
 if record=='LE':b['model']=b.model+'_'+b.member
 a=u[(u.record==record)&(u.start>2014)].copy();fields=[f('k','kf',0),f('n','nf',0),f('p0'),f('f'),f('EPR',t=.02,mode='rel'),f('EPR','EPR',0,'sign')]
 if 'k0'in b:
    a['k0']=np.rint(a.p0*34);a['n0']=34;fields.extend([f('k0',t=0),f('n0',t=0)])
 ck(n,a,b,key,fields)
su=ours('headline_cmip6');kk=['country','R','scenario','trigger']
for n in ['r2_results','r4_results_expanding']:
 z=ref(n);b=z[z.record.str.startswith('C_')&z.record.str.endswith('2041-2070')].copy();b['scenario']=b.record.str.split('_').str[2]
 ck(n+'_C_future',su,b,kk,[f('EPR',t=.02,mode='rel'),f('lo','EPR_mm05',.02,'rel'),f('hi','EPR_mm95',.02,'rel'),f('above','n_EPR_gt1',0),f('p','wilcoxon_p',.005)])
 ck(n+'_primary',su,b[b.primary],kk,[f('p_holm','wilcoxon_p_holm',0,'side'),f('EPR','EPR',0,'sign')])
 for rec in ['I','P']:
    b=z[z.record.str.startswith(rec+'_')];a=u[u.record==rec]
    if rec=='P':a=a.groupby(['country','R','trigger'])[['p0','f','EPR']].median().reset_index()
    ck(n+'_'+rec,a,b,['country','R','trigger'],[f('p0'),f('f'),f('EPR',t=.02,mode='rel'),f('EPR','EPR',0,'sign')])
for n,rec in [('r3_pool_cmip6_model_level','C'),('r3_pool_le_member_level','LE'),('r4_pool_cmip6_model_level_expanding','C')]:
 b=ref(n);a=ours('pool').query('record==@rec')
 if rec=='LE':b['model']=b.model+'_'+b.member
 pairs=[('p1','P_N_ge1'),('p2','P_N_ge2'),('p3','P_N_eq3'),('EN','EN'),('varN','VarN'),('p2_ind','P_N_ge2_indep')]
 for aa,bb in [('TCD','BFA'),('TCD','NER'),('BFA','NER')]:pairs +=[(aa+'_'+bb,'co_'+aa+'-'+bb),('lift_'+aa+'_'+bb,'lift_'+aa+'-'+bb)]
 ck(n,a,b,['model','scenario','start','trigger'],[f(x,y) for x,y in pairs]+[f('VR',t=.02,mode='rel')])
ck('r3_enso_weights',ours('enso_weights'),ref('r3_enso_weights'),['country','model'],[f('weight',t=.001),f('r','r_model'),f('r34','r_obs_1981_2014')])
for n in ['r3_enso_weighted','r4_enso_weighted_expanding']:
 ck(n,ours('weighted_headline'),ref(n),kk,[f('weighted_median','weighted_median_EPR',.02,'rel'),f('weighted_delta','weighted_mean_dF'),f('weighted_above','weighted_frac_EPR_gt1')])
ck('r2_enso_model_r',ours('enso_models').query("record=='C'"),ref('r2_enso_model_r'),['model','scenario','start','country'],[f('r')])
ck('r2_enso_observed',ours('enso_observed'),ref('r2_enso_observed'),['country'],[f('r'),f('p_two'),f('spearman'),f('lo90','r90lo'),f('hi90','r90hi'),f('n_el','n_elnino',0),f('p_el','trig_rate_elnino'),f('p_other','trig_rate_other'),f('p_fisher','fisher_exact_p'),f('p_stability','fisher_z_p'),f('gate','gate_pass',0)])
ck('r2_ts_tos_check',ours('ts_tos_check'),ref('r2_ts_tos_check'),['model'],[f('r','r_monthly_anom')])
ck('r2_enso_conditional_counts',ours('enso_country_counts').query("record=='C'"),ref('r2_enso_conditional_counts'),['model','scenario','country','start'],[f('k_el','ev_en',0),f('n_el','n_en',0),f('k_not','ev_not',0),f('n_not',t=0)])
def weightfix(s):return s.split('/')[0] if s.startswith('W1') else s.split('_')[0]
b=ref('r4_arc_weight_sets');b['weight']=b.weight_set.map(weightfix)
ck('r4_arc_weight_sets',ours('coverage_weights'),b,['weight'],[f(c,t=.001) for c in ['TCD','BFA','NER']])
b=ref('r4_pool_weighted');b['weight']=b.weight_set.map(weightfix)
a=ours('weighted_pool').query("record!='LE'").copy()
a=a[~((a.record=='C')&(a.start==1981)&(a.scenario=='ssp585'))]
a['archive_record']=a.apply(lambda z: f'I_CHIRPS_{z.start}-{z.end}' if z.record=='I' else ('P_PHYDA_1001-2000' if z.record=='P' else f'C_CMIP6_{"historical" if z.start==1981 else z.scenario}_{z.start}-{z.end}'),axis=1)
a=a.groupby(['archive_record','trigger','weight'])[['mean','sd','VR_w','p_half']].median().reset_index()
b['archive_record']=b.record
ck('r4_pool_weighted',a,b,['archive_record','trigger','weight'],[f('mean','EP'),f('sd','SDP'),f('VR_w',t=.02,mode='rel'),f('p_half','P_P_ge05')])
for n in ['r3_le_decomposition','r4_le_decomposition_expanding']:
 b=ref(n);a=ours('large_ensembles')
 for model in ['CanESM5','MIROC-ES2L']:
    ck(n+'_'+model,a[a.model==model],b,kk,[f('forced',model+'_mean_dF'),f('sigma_int',model+'_sigma_int'),f('above',model+'_frac_EPR_gt1'),f('below',model+'_frac_EPR_lt1'),f('n',model+'_n',0),f('sigma_mm','sigma_MM'),f('pooled_int','sigma_int_pooled'),f('variance_share','internal_share_raw',.02,'rel')])
# Complete record-level point summaries for both future horizons.
for n in ['r2_results','r4_results_expanding']:
 b=ref(n);b=b[b.record.str.startswith('C_')].copy();b['scenario']=b.record.str.split('_').str[2];b['start']=b.record.str.split('_').str[3].str[:4].astype(int)
 cols=['scenario','country','R','start','trigger'];a=u.query("record=='C' and start>2014").groupby(cols)[['f','p0','EPR']].median().reset_index()
 ck(n+'_all_C_points',a,b,cols,[f('f'),f('p0'),f('EPR',t=.02,mode='rel'),f('EPR','EPR',0,'sign')])
b=ref('r2_results');b=b[b.record.str.startswith('I_')&(b.trigger=='absolute')]
ck('r2_I_uncertainty',ours('observed_uncertainty'),b,['country','R'],[f('cp_lo','f_lo'),f('cp_hi','f_hi'),f('boot_lo','f_boot05'),f('boot_hi','f_boot95')])
b=ref('r2_results');b=b[b.record.str.startswith('P_')&(b.trigger=='absolute')]
ck('r2_P_uncertainty',ours('paleo_calibration_ci'),b,['country','R'],[f('lo90','f_lo'),f('hi90','f_hi')])
b=ref('r2_enso_conditional');b=b[b.status=='run']
for state,tag in [('el','EN'),('not','notEN')]:
 a=ours('gated_enso_pricing');a=a[a.state==state]
 ck('r2_enso_conditional_'+state,a,b,['country','scenario'],[f('p0','P_trig_'+tag+'_base'),f('f','P_trig_'+tag+'_fut'),f('EPR','EPR_'+tag,.02,'rel'),f('lo90','EPR_'+tag+'_05',.02,'rel'),f('hi90','EPR_'+tag+'_95',.02,'rel')])
for n in ['r3_pool_cmip6_change_tests','r4_pool_change_tests_expanding']:
 b=ref(n);b['metric']=b.metric.replace({'P_N_ge2':'p2','P_N_eq3':'p3','P_N_ge1':'p1'});b=b[b.metric.isin(['p1','p2','p3','VR'])]
 ck(n,ours('pool_changes'),b,['metric','scenario','trigger'],[f('median_change'),f('p_descriptive','wilcoxon_p')])
b=ref('r4_elnino_cotrigger');a=ours('enso_pool')
for source,record in [('CMIP6','C'),('LE','LE')]:
 x=b[b.source==source].copy()
 if record=='LE':x['model']=x.model+'_'+x.member
 aa=a.query("record==@record and scenario=='ssp245' and start==1981")
 ck('r4_elnino_cotrigger_'+source,aa,x,['trigger','model'],[f('n_el','n_en',0),f('k_el','k2_en',0),f('n_other','n_not',0),f('k_other','k2_not',0),f('D')])
pd.DataFrame(S).to_csv(out/'checks.csv',index=False);pd.DataFrame(F,columns=['table','field','key','archived','frozen','error']).to_csv(out/'outside_tolerance.csv',index=False);pd.DataFrame(K,columns=['table','field','key','archived','frozen','abs_diff','outside_tolerance']).to_csv(out/'numeric_differences.csv',index=False)
print(pd.DataFrame(S).groupby('table')[['compared','failed']].sum().to_string())
