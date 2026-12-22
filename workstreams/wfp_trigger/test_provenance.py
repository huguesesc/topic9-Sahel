"""Offline checks on range provenance and precision of the published AOI extracts."""
import csv, hashlib, re, unittest, json
from pathlib import Path
from benchmark import HERE, JAS, SPECS, read_rain, outputs
class RainEvidence(unittest.TestCase):
    def test_observed_2024_is_project_only(self):
        with (HERE/'rainfall_comparison.csv').open() as f: rows=[r for r in csv.DictReader(f) if r['year']=='2024']
        self.assertEqual({r['iso3'] for r in rows},{'BFA','NER'})
        self.assertTrue(all(r['cal_start']=='1994' and r['cal_end']=='2023' for r in rows))
        self.assertTrue(all(r['stylised_event'] in ('0','1') for r in rows))
    def test_mirror_manifest(self):
        if not (HERE/'mirror_manifest.csv').exists():
            if (HERE/'mayoct_aoi.csv').exists():self.fail('six-month data without provenance')
            self.skipTest('no six-month estimate claimed')
        with (HERE/'mirror_manifest.csv').open() as f: rows=list(csv.DictReader(f))
        meta=json.loads((HERE/'coverage.json').read_text());end=meta['coverage_end']
        self.assertEqual(len(rows),meta['source_months_obtained'])
        self.assertGreaterEqual(end,2015)
        self.assertEqual({(int(r['year']),int(r['month'])) for r in rows},{(y,m) for y in range(1981,2025) for m in range(5,11) if f'{y}-{m:02d}' not in meta['missing']})
        for r in rows:
            self.assertRegex(r['sha256_range'],r'^[0-9a-f]{64}$');self.assertGreater(int(r['range_end']),int(r['range_start']))
            self.assertTrue(r['etag'])
        with JAS.open() as f:jas=read_rain(f)
        with (HERE/'mayoct_aoi.csv').open() as f:mo=read_rain(f,last=end)
        for y in range(1981,end+1):
            rr=[r for r in rows if int(r['year'])==y]
            for c in SPECS:
                self.assertLess(abs(sum(float(r[c]) for r in rr if int(r['month']) in (7,8,9))/3-jas[y][c]),0.1)
                self.assertAlmostEqual(sum(float(r[c]) for r in rr)/6,mo[y][c],places=7)
if __name__=='__main__':unittest.main()
