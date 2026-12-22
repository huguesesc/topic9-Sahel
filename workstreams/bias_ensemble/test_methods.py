"""Check identity, endpoint/tie handling, retrospective ranks, denominators and time isolation."""
import unittest
import numpy as np
from methods import map_block, mapped_path, metrics, quant, ranks, transfer, window_details
class SensitivityTests(unittest.TestCase):
    def test_weibull_and_ties(self):
        self.assertEqual(quant([8, 12, 16], .375), 10.)
        np.testing.assert_allclose(ranks([2, 1, 2]), [.625,.25,.625])
    def test_qdm_proportional_shift_from_rank_matched_baseline(self):
        h = np.array([2., 4., 7., 9.]); o=np.array([3.,6.,8.,15.])
        np.testing.assert_allclose(map_block(h, h, o, "qdm"),o)
        np.testing.assert_allclose(map_block(h*1.3,h,o,"qdm"),o*1.3)
    def test_explicit_nonpositive_reference(self):
        with self.assertRaises(ValueError):
            transfer([2],[0,1],[2,3],[.1])
    def test_prebaseline_future_independence_and_tail(self):
        y=np.arange(1950,2071); x=np.linspace(2.,7.,len(y))
        o=np.linspace(30.,90.,34)
        z=mapped_path(x,y,o,"qdm")
        self.assertAlmostEqual(z[0],x[0]*(o[0]/x[y==1981][0]))
        f=x.copy(); f[y>=2041]*=1.7
        np.testing.assert_allclose(mapped_path(f,y,o,"qdm")[y<=2040],z[y<=2040])
    def test_trigger_uses_past_not_future(self):
        y=np.arange(1950,2071); x=np.random.default_rng(32).uniform(1,10,len(y))
        for t in ("percentile","expanding"):
            e0,p0=window_details(x,y,2015,2020,4,t)
            z=x.copy();z[y>2020]=0
            e1,p1=window_details(z,y,2015,2020,4,t)
            np.testing.assert_array_equal(e0,e1); np.testing.assert_array_equal(p0,p1)
    def test_controls_and_undefined_rolling(self):
        y=np.arange(1950,2071); x=np.arange(1.,122.)
        raw=list(metrics(x,y,4,2015,2040))
        scaled=list(metrics(x*1.5,y,4,2015,2040))
        self.assertTrue(np.isnan(raw[1]["EPR"]))
        for a,b in zip(raw,scaled):
            self.assertEqual(a["kf"],b["kf"]); self.assertEqual(a["p0"],b["p0"])
        self.assertIsNone(raw[2]["k0"]); self.assertGreater(raw[2]["p0"],0)
if __name__=="__main__":
    unittest.main()
