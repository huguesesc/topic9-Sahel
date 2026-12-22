import unittest
import numpy as np
from prospective import historic_prob, quant, prospective, metrics, window_details, mapped_path

class ProspectiveTests(unittest.TestCase):
    def test_midpoints_ties_and_tails(self):
        # Weibull probabilities = 1/5, (2+3)/(2*5), 4/5.
        np.testing.assert_allclose(historic_prob([-1,1,2,3,5,20],[1,3,3,5]),
                                   [.2,.2,.35,.5,.8,.8])
        np.testing.assert_equal(quant([1,2,3], [0,.5,1]), [1,2,3])

    def test_first_projection_year_worked_example(self):
        years = np.arange(1950,2016)
        raw = np.arange(1.,67.)
        # Historical 1981..2014 = 32,..,65; obs = 2*historical+10.
        obs = 2*raw[31:65]+10
        raw[65] = 36 # smallest of 1985..2014
        p = 1/31; qh = 32+(35*p-1)
        expected = 36*(2*qh+10)/qh
        self.assertAlmostEqual(prospective(raw,years,obs,"prior30")[-1],expected,places=12)
        # If the evaluation year were wrongly inserted as another tie, result differs.
        p_bad = 1.5/32; qh_bad = 32+(35*p_bad-1)
        self.assertNotAlmostEqual(expected,36*(2*qh_bad+10)/qh_bad,places=8)

    def test_prefix_state_thresholds_and_pricing(self):
        years = np.arange(1950,2071)
        rng = np.random.default_rng(212); x = rng.uniform(3,80,len(years)); obs = rng.uniform(1,50,34)
        for rule in ("prior30","prior_expanding"):
            y = prospective(x,years,obs,rule)
            for t in (2015,2041,2050,2069):
                end=t-1950+1
                z = prospective(x[:end],years[:end],obs,rule)
                altered=x.copy();altered[end:]=x[end:]*0.031+800
                yp = prospective(altered,years,obs,rule)
                np.testing.assert_array_equal(z,y[:end]); np.testing.assert_array_equal(z,yp[:end])
                for trig in ("percentile","expanding"):
                    a=window_details(z,years[:end],2015,t,4,trig)
                    b=window_details(yp,years,2015,t,4,trig)
                    for lhs,rhs in zip(a,b): np.testing.assert_array_equal(lhs,rhs)
                self.assertEqual(list(metrics(z,years[:end],4,2015,t)),list(metrics(yp,years,4,2015,t)))

    def test_scale_and_origin_history(self):
        years = np.arange(1950,2071)
        x=np.random.default_rng(9).uniform(5,200,len(years)); obs=2*x[31:65]
        for rule in ("prior30","prior_expanding"):
            z=prospective(x,years,obs,rule)
            np.testing.assert_allclose(z,x*2,rtol=1e-14,atol=0)
            self.assertEqual(list(metrics(z,years,4,2041,2070)),list(metrics(x,years,4,2041,2070)))
        yearly=np.random.default_rng(8).uniform(12,280,34)
        legacy=mapped_path(x,years,yearly,"qdm")
        for rule in ("prior30","prior_expanding"):
            np.testing.assert_array_equal(prospective(x,years,yearly,rule)[:65],legacy[:65])

if __name__=="__main__":
    unittest.main()
