"""Regression and boundary tests; not tests of real insurance outcomes."""
import csv, unittest
from pathlib import Path
from collections import Counter, defaultdict
from pilot import flag

def read(n):
    with (Path(__file__).resolve().parent/n).open() as f: return list(csv.DictReader(f))
class PilotTests(unittest.TestCase):
    def test_flag(self):
        self.assertEqual(flag(.9,[1]*5),(0,1))
        self.assertEqual(flag(0,[1]*5),(1,1))
        self.assertIsNone(flag(1,[1,1,1,None,1])[0])
        self.assertIsNone(flag(1,[0]*5)[0])
    def test_selection(self):
        rows=read('crosswalk.csv'); parts=defaultdict(list)
        self.assertEqual(len({(r['iso'],r['fnid']) for r in rows}),len(rows))
        for r in rows:
            self.assertEqual(int(r['selected']),int(float(r['fraction_unit_in_aoi'])>=.99))
            if r['selected']=='1': parts[r['iso']].append(r)
        for g in read('geography.csv'):
            sel=parts[g['iso']];self.assertEqual(len(sel),int(g['selected_units']))
            self.assertAlmostEqual(sum(float(r['in_aoi_km2']) for r in sel)/float(g['aoi_area_km2']),float(g['fraction_aoi_covered']),delta=.001)
    def test_coverage_and_flags(self):
        rows=read('year_panel.csv'); self.assertEqual(len(rows),120)
        self.assertEqual(len(set((r['iso'],r['system'],r['crop'],r['year']) for r in rows)),120)
        d=defaultdict(Counter)
        for r in rows:
            d[r['iso'],r['system'],r['crop']][r['status']]+=1
            if r['complete_yield_t_ha']:
                self.assertEqual(r['expected_units'],r['units_valid'])
                self.assertAlmostEqual(float(r['complete_yield_t_ha']),float(r['valid_production_t'])/float(r['valid_area_ha']),places=5)
            else: self.assertEqual(r['status'],'missing_current')
            if r['status'].startswith('missing'): self.assertEqual(r['low_yield'],'')
            else: self.assertEqual(int(r['low_yield']),int(float(r['complete_yield_t_ha'])<.9*float(r['baseline_median_t_ha'])))
        for r in read('counts.csv'):
            k=(r['iso'],r['system'],r['crop'])
            self.assertEqual(sum(d[k].values()),15)
            for st in ['both','rain_only','yield_only','neither','missing_current','missing_baseline']: self.assertEqual(d[k][st],int(r[st]))
    def test_trigger_year_is_unmatched(self):
        rs=[r for r in read('year_panel.csv') if r['rain_trigger']=='1']
        self.assertEqual([(r['iso'],r['year'],r['units_valid'],r['expected_units'],r['status']) for r in rs],[('NE','2017','51','61','missing_current')]*2)
