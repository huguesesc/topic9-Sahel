"""Standalone cross-check using scalar recursion at sampled cells (not an independent team)."""
import argparse,csv,hashlib,math,struct,json,datetime
from pathlib import Path
from run import decode, D
import numpy as np

def tally(cache):
    read=lambda f:list(csv.DictReader((D/f).open()))
    source=read('input_manifest.csv'); idx=read('primary_cell_coverage.csv');sy=read('season_coverage.csv');missing=read('missing_cell_days.csv')
    annual=read('annual.csv'); comparisons=read('comparisons.csv'); cov=json.loads((D/'coverage.json').read_text())
    assert len({(r['country'],r['offset_days'],r['storage_mm'],r['year']) for r in annual})==len(annual)
    assert len(source)==90
    for r in source:
        y=int(r['year']); rect=tuple(int(r[k]) for k in ['y0','y1','x0','x1'])
        raw=(cache/(str(y)+'_'+str(rect[2])+'.dods')).read_bytes();assert hashlib.sha256(raw).hexdigest()==r['sha256_dap2']
    checks=0
    for c in ('BFA','TCD','NER'):
        keep=[int(r['year']) for r in sy if r['country']==c and int(r['in_analysis'])]
        for y in (keep[0],next(y for y in keep if y>2010),keep[-1]):
            miss={(r['lat'],r['lon']) for r in missing if r['country']==c and r['year']==str(y)}
            good=[r for r in idx if r['country']==c and (r['lat'],r['lon']) not in miss]
            frac=next(float(r['valid_area_fraction']) for r in sy if r['country']==c and int(r['year'])==y)
            assert frac>=.95 and math.isclose(sum(float(r['weight']) for r in good),frac)
            daily={}
            for r in source:
                if int(r['year'])!=y:continue
                rect=tuple(int(r[k]) for k in ['y0','y1','x0','x1']);a,b,l,h=rect
                z=decode((cache/f'{y}_{l}.dods').read_bytes(),y,rect)
                for cell in good:
                    j,i=int(cell['iy']),int(cell['ix'])
                    if l<=i<=h:daily[j,i]=z[:,j-a,i-l]
            # Independently accumulate complete area cells one at a time; compare to exported output.
            for cap,start in [(60,0),(30,-7),(90,7)]:
                mm=pct=0;weight=sum(float(r['area_km2']) for r in good)
                for cell in good:
                    j,i=int(cell['iy']),int(cell['ix']);w=float(cell['area_km2'])/weight
                    seq=daily[j,i][start+7:start+7+92];store=cap/2;et=[]
                    dem=[2.5]*20+[4.25]*25+[5.25]*30+[3.5]*17
                    for rain,d in zip(seq,dem):
                        available=min(float(rain)+store,cap);next_store=max(available-d,0.)
                        et.append(available-next_store);store=next_store
                    mm+=w*math.fsum(map(float,seq));pct+=w*100*math.fsum(et)/math.fsum(dem)
                row=next(r for r in annual if r['country']==c and int(r['year'])==y and int(r['storage_mm'])==cap and int(r['offset_days'])==start)
                assert abs(float(row['rain_mm'])-mm)<1e-6 and abs(float(row['water_cell_pct'])-pct)<1e-6
                checks+=1
    for r in comparisons:
        v=[a for a in annual if a['country']==r['country'] and a['storage_mm']==r['storage_mm'] and a['offset_days']==r['offset_days'] and int(a['year'])>2010]
        keys=('rain_flag','water_cell_flag') if r['comparison']=='rain_vs_cell' else ('water_cell_flag','water_aggregate_flag')
        for a,b,k in [(1,1,'both'),(1,0,'a_only'),(0,1,'b_only'),(0,0,'neither')]:
            assert sum((int(row[keys[0]]),int(row[keys[1]]))==(a,b) for row in v)==int(r[k])
    print(f'{len(source)} input hashes; {checks} scalar replays; {len(comparisons)} contingency tables OK')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--cache',required=True,type=Path);tally(p.parse_args().cache)
