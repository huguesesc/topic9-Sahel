"""Validate omitted duplicates; do not restore or redistribute their physical copies."""
from pathlib import Path
import argparse,hashlib
import pandas as pd
from replicate import HERE,ROOT,verify

def run(out):
    rows,n=verify(ROOT)
    frag=pd.read_csv(ROOT/'data/feasibility/r3_le_plan.csv')[['model','member','exp']].drop_duplicates().to_csv(index=False,lineterminator='\n').encode('utf8')
    match=(rows.sha256==hashlib.sha256(frag).hexdigest())&(rows.bytes==len(frag))
    assert match.sum()==2
    rows.loc[match,'verified_archive_match']='RECONSTRUCTED(data/feasibility/r3_le_plan.csv:model,member,exp;first occurrence;LF)'
    rows.to_csv(out/'excluded_input_map.csv',index=False)
    un=rows[rows.verified_archive_match=='']
    assert len(un)==4 and un.sha256.nunique()==1 and un.bytes.eq(136026943).all()
    print(f'{n} archived files; {len(rows)-len(un)}/{len(rows)} omissions resolved; one unique missing file ({len(un)} paths).')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=HERE/'results');run(p.parse_args().output)
