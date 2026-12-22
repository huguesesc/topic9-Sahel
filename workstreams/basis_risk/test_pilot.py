import unittest
from pilot import HERE, RET, outcome, percentile, rows, summarize, render

class PilotChecks(unittest.TestCase):
    def test_weibull_hand_calculation(self):
        for r in (3,4):
            self.assertAlmostEqual(percentile(list(range(1,31)),r),31/r)
        with self.assertRaises(ValueError):
            percentile(list(range(29)),4)

    def test_yield_threshold_and_missingness(self):
        base=[60,80,100,200,300]
        self.assertEqual(outcome(90,base),(100,0,''))
        self.assertEqual(outcome(89.9,base),(100,1,''))
        self.assertEqual(outcome(None,base),(100,None,'missing_current_yield'))
        self.assertEqual(outcome(100,[1,None,3,4,5])[2],'incomplete_prior_yields')
        self.assertEqual(outcome(100,[1,0,3,4,5])[2],'incomplete_prior_yields')

    def test_coverage_and_partition(self):
        r=list(rows())
        self.assertEqual(len({(d['iso3'],d['year']) for d in r}),45)
        for d in r:
            self.assertEqual((d['cal_start'],d['cal_end']), (d['year']-30,d['year']-1))
            self.assertEqual(d['cal_end']-d['cal_start']+1,30)
        for s in summarize(r):
            self.assertEqual(s['matched']+s['unmatched'],s['eligible'])
            self.assertEqual(s['both']+s['neither']+s['rain_only']+s['yield_only'],s['matched'])
        self.assertEqual({(d['iso3'],d['year']) for d in r if d['status']=='unmatched'},
                         {(c,2025) for c in RET})

    def test_manual_check_niger_2017(self):
        r=next(d for d in rows() if (d['iso3'],d['year'])==('NER',2017))
        self.assertEqual(r['status'],'rain_only')
        self.assertEqual(r['national_yield_kg_ha'],541.9)
        self.assertAlmostEqual(r['previous5_median_kg_ha'],520.3)

    def test_output_bytes(self):
        r=list(rows())
        for fn, items in [('counts.csv',list(summarize(r))),('country_year.csv',r)]:
            self.assertEqual((HERE/fn).read_bytes(),render(items).encode())

if __name__=='__main__':
    unittest.main()
