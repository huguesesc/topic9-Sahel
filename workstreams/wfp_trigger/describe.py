"""Summarise matched-duration event years and JAS-control residuals, offline."""
import csv
from benchmark import HERE, JAS, SPECS, read_rain, render
def summary():
    with (HERE/'rainfall_comparison.csv').open() as f: rows=list(csv.DictReader(f))
    out=[]
    for c,design in SPECS.items():
        for r in (design,25):
            sel=[x for x in rows if x['iso3']==c and int(x['return_period'])==r]
            available={int(x['year']) for x in sel if x['season']=='May-Oct'}
            if not available or min(available)!=2011 or len(available)!=max(available)-2010:raise ValueError('invalid held-out years')
            sel=[x for x in sel if int(x['year']) in available]
            if len(sel)!=2*len(available):raise ValueError('unpaired seasons')
            flags={k:{int(x['year']) for x in sel if x['season']==k and x['stylised_event']=='1'} for k in ('JAS','May-Oct')}
            a,b=flags['JAS'],flags['May-Oct']
            fmt=lambda z: ' '.join(str(y) for y in sorted(z))
            out.append([c,r,min(available),max(available),len(available),len(a&b),len(a-b),len(b-a),len(available)-len(a|b),fmt(a),fmt(b)])
    return render(['iso3','R','start','end','n_years','both','JAS_only','MayOct_only','neither','JAS_event_years','MayOct_event_years'],out)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--check',action='store_true');a=p.parse_args();path=HERE/'duration_summary.csv';s=summary()
    if a.check:
        if path.read_bytes()!=s.encode():raise ValueError('duration summary differs')
    else:path.write_bytes(s.encode())
