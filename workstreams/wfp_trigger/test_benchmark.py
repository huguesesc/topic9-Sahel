import csv, math, unittest
from benchmark import HERE, JAS, SPECS, applicable, comparisons, outputs, read_rain, share, threshold
class Benchmark(unittest.TestCase):
    def test_all_six_curves(self):
        with (HERE/'parameters.csv').open() as f: terms=list(csv.DictReader(f))
        self.assertEqual({(r['iso3'],r['route']) for r in terms},{(c,k) for c in ('BFA','MLI','NER') for k in ('primary','backup')})
        self.assertEqual(len(terms),6)
        for r in terms:
            a,e=float(r['attachment']),float(r['exhaustion'])
            for x,expected in [(a+.0001,0),(a,.5),((a+e)/2,.75),(e,1),(e-.0001,1)]:
                self.assertAlmostEqual(share(x,a,e),expected)
        with self.assertRaises(ValueError):share(math.nan,-1,-2)
    def test_route_not_a_second_trigger(self):
        self.assertEqual(applicable('valid',-.3,-2),('primary',-.3))
        self.assertEqual(applicable('failed_confirmed',None,-2),('backup',-2))
        for args in [('unknown',None,-2),('valid',None,-2),('failed_confirmed',None,None)]:self.assertEqual(applicable(*args),(None,None))
    def test_priors_and_equal_values(self):
        h={y:{'BFA':y} for y in range(1981,2012)}
        self.assertAlmostEqual(threshold(h,2011,'BFA',25),1981.24)
        h[2011]['BFA']=-1000
        self.assertAlmostEqual(threshold(h,2011,'BFA',25),1981.24)
        with self.assertRaises(KeyError):threshold({},2011,'BFA',25)
        constant={year:{c:10. for c in ('BFA','NER')} for year in range(1981,2025)}
        self.assertTrue(all(row[-1]==0 for row in comparisons({'JAS':constant})))
        with JAS.open() as f:h=read_rain(f)
        rows=comparisons({'JAS':h});self.assertEqual(len(rows),56)
        self.assertTrue(all(b-a==29 and b==y-1 for c,y,s,r,a,b,*_ in rows))
        self.assertEqual(len(outputs()['synthetic_curve_checks.csv'].splitlines()),31)
if __name__=='__main__':unittest.main()
