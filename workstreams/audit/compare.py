"""Audit historical replays in the stage. Never compare embedded outputs as if rerun."""
import argparse, hashlib, json
from pathlib import Path
import pandas as pd
import numpy as np

def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def compare(base,stage):
    output=[]
    jobs={'r2':'r2_analysis','r3':'r3_analysis','r4':'r4_analysis'}
    for orig in sorted((base/'data').glob('r[234]_*.csv')):
        job=jobs[orig.name[:2]] if orig.name!='r3_delta_diag.csv' else 'r3_delta_diag'
        marker=stage/'logs'/f'{job}.exit'
        if not(marker.exists() and marker.read_text().strip()=='0'): raise ValueError(f'{job}: no completed success marker')
        actual=stage/'data'/orig.name
        a,b=pd.read_csv(orig),pd.read_csv(actual)
        o=dict(file=orig.name,rows=len(a),columns=len(a.columns),byte_identical=sha(orig)==sha(actual),schema_and_row_count_match=(list(a)==list(b) and a.shape==b.shape),differing_cells=0,numeric_columns={},other_columns={})
        if not o['schema_and_row_count_match']: raise AssertionError(o)
        for c in a:
            na=a[c].isna() & b[c].isna(); neq=~(a[c].eq(b[c]) | na)
            if not neq.any(): continue
            count=int(neq.sum());o['differing_cells']+=count
            if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
                d=(a[c].astype(float)-b[c].astype(float)).abs();o['numeric_columns'][c]={'changed':count,'max_abs':float(d.max()) if np.isfinite(d.max()) else None,'missing_or_nonfinite_disagreements':int((neq & ~np.isfinite(d)).sum())}
            else:o['other_columns'][c]=count
        output.append(o)
    return output

def r2(base,stage):
    path=stage/'analysis/codex_r2/work/out'; d=base/'data'
    def merge(a,b,keys):return a.merge(b,on=keys,how='outer',validate='one_to_one',indicator=True,suffixes=('_a','_b'))
    keys=['record','trigger','country','R']
    m=merge(pd.read_csv(d/'r2_results.csv'),pd.read_csv(path/'rep_results.csv'),keys)
    assert len(m)==60 and m._merge.eq('both').all()
    out={'summary_rows':len(m),'bad_frequency_rows':int(((m.f_a-m.f_b).abs()>.005).sum()),'bad_p0_rows':int(((m.p0_a-m.p0_b).abs()>.005).sum())}
    bad=(m.EPR_a-m.EPR_b).abs()>.02*m.EPR_a.abs().clip(lower=1e-12)
    out['epr_outside_relative_2pct']=m.loc[bad,keys+['EPR_a','EPR_b']].to_dict('records')
    g=m[m.primary & m.wilcoxon_p_holm_a.notna()]
    out['primary_holm_cells']=len(g);out['holm_rejection_disagreements']=int(((g.wilcoxon_p_holm_a<.05)!=(g.wilcoxon_p_holm_b<.05)).sum())
    out['primary_sign_disagreements']=int((np.sign(g.EPR_a-1)!=np.sign(g.EPR_b-1)).sum())
    out['max_primary_unadjusted_p_difference']=float((g.wilcoxon_p_a-g.wilcoxon_p_b).abs().max())
    m=merge(pd.read_csv(d/'r2_cmip6_model_level.csv'),pd.read_csv(path/'rep_cmip6_model_level.csv'),['model','ssp','period','trigger','country','R'])
    assert len(m)==600 and m._merge.eq('both').all()
    out['model_rows']=len(m);out['model_count_disagreements']={c:int((m[c+'_a']!=m[c+'_b']).sum()) for c in ('k0','n0','kf','nf')}
    out['replication_self_checks']=json.loads((path/'validation.json').read_text())
    return out
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('stage',type=Path);ap.add_argument('target_json',type=Path)
    args=ap.parse_args();base=Path(__file__).resolve().parents[2]
    # SHA256SUMS pins the historical reference outputs; no dependent output may be silently used as a reference.
    for line in (base/'SHA256SUMS').read_text().splitlines():
        h,n=line.split('  ',1)
        if n.startswith('./data/r') and n.endswith('.csv') and sha(base/n)!=h: raise ValueError('reference changed: '+n)
    report={'comparison':'CSV values compared in historical row order; positives need inspection, no automatic acceptance by tolerance.', 'primary_tables':compare(base,args.stage),'round2_replication':r2(base,args.stage)}
    for r in (3,4):
        p=args.stage/f'analysis/codex_r{r}/compare_r{r}.json'
        marker=args.stage/'logs'/f'compare_r{r}.exit'
        if not(marker.exists() and marker.read_text().strip()=='0'): raise ValueError(f'round {r}: comparison not run')
        report[f'round{r}_replication']=[{k:v for k,v in row.items() if k in ('table','rows_me','rows_cx','unmatched') or (k.endswith(('_nbad','_missing')) and v)} for row in json.loads(p.read_text())]
    args.target_json.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
