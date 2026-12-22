import csv
import io
import math
import statistics
import unittest
from pathlib import Path
import pilot as p


class TimingPilot(unittest.TestCase):
    def test_equal_total_different_timing(self):
        even, late = [4.0]*92, [0.0]*91+[368.0]
        self.assertEqual(sum(even),sum(late))
        self.assertGreater(p.balance(even,60)[0],p.balance(late,60)[0])

    def test_boundary_and_mass(self):
        xs=[0,90,2,8]*23
        for k in p.CAPS:
            score,used,drained,end=p.balance(xs,k)
            self.assertGreaterEqual(end,0); self.assertLessEqual(end,k)
            self.assertAlmostEqual(k/2+sum(xs),used+drained+end)
            self.assertAlmostEqual(score,100*used/373.25)
        self.assertEqual(p.balance([60]*92,60)[0],100)
        self.assertAlmostEqual(p.balance([0]*92,60)[1],30)

    def test_invalid_and_missing(self):
        for bad in (-999, float("nan"), float("inf")):
            with self.assertRaises(ValueError): p.balance([0]*91+[bad],60)
        x=dict.fromkeys(p.keys(2001),0)
        self.assertEqual(len(p.season(x,2001)),92)
        del x["20010731"]
        self.assertIsNone(p.season(x,2001))
        x["20010731"]=-999
        self.assertIsNone(p.season(x,2001))
        with self.assertRaises(ValueError): p.unique([("a",0),("a",0)])

    def test_weibull_and_ties(self):
        xs=list(range(1,31))
        self.assertAlmostEqual(p.quantile(xs),statistics.quantiles(xs,n=3,method="exclusive")[0])
        self.assertFalse(5<p.quantile([5]*30))
        self.assertIsNone(p.contingency([0,0],[0,0])["jaccard"])
        self.assertEqual(p.contingency([1,1,0,0],[1,0,1,0]),dict(both=1,first_only=1,second_only=1,neither=1,jaccard=1/3))

    def test_crosscheck_alternate_storage_recurrence(self):
        series=p.values(p.HERE/"niamey_jas_daily.csv")
        with (p.HERE/"annual.csv").open() as f: annual=list(csv.DictReader(f))
        self.assertEqual(len(annual),45)
        for row in annual:
            y=int(row["year"])
            for k in p.CAPS:
                storage=k/2; unmet=0.
                for i,day in enumerate(p.keys(y),start=1):
                    rain=p.nonnegative(series[day])
                    demand=5*(.50 if i<=20 else .85 if i<=45 else 1.05 if i<=75 else .70)
                    deficit=demand-min(k,storage+rain)
                    unmet+=max(0,deficit)
                    storage=max(0,-deficit)
                self.assertAlmostEqual(100*(1-unmet/373.25),float(row[f"water_{k}_pct"]),places=7)

    def test_no_lookahead_and_reject_incomplete_pair(self):
        x=p.values(p.HERE/"niamey_jas_daily.csv")
        aoi={y:y-1980 for y in p.YEARS}
        _,base=p.compute(x,aoi)
        for day in p.keys(2020): x[day]=999
        _,changed=p.compute(x,aoi)
        self.assertEqual(changed["thresholds"],base["thresholds"])
        del x["20050731"]
        _,missing=p.compute(x,aoi)
        self.assertEqual(missing["excluded_years"],[2005])
        self.assertEqual(missing["n_calibration"],29)

if __name__=="__main__": unittest.main()
