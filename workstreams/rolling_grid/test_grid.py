import unittest
import numpy as np
from grid import threshold, flags, trailing, events, sign, Y

class GridTest(unittest.TestCase):
    def test_three_estimators(self):
        x=np.array([0,1,2,3,4,5,6,7])
        self.assertEqual(threshold(x,4,"weibull"),1.25)
        self.assertEqual(threshold(x,4,"linear"),1.75)
        self.assertEqual(threshold(x,4,"inverted_cdf"),1)
    def test_exact_tie_no_display_rounding(self):
        z=np.array([1-1e-14,1.,1+1e-14])
        np.testing.assert_array_equal(flags(z,1.,"strict"),[1,0,0])
        np.testing.assert_array_equal(flags(z,1.,"inclusive"),[1,1,0])
    def test_lookback_boundaries(self):
        for w in (15,20,25,30):
            ref,now=trailing(Y,w)
            np.testing.assert_array_equal(ref[:,0],now-w)
            np.testing.assert_array_equal(ref[:,-1],now-1)
            self.assertEqual((now[0],now[-1],len(now[:34])),(1981,2070,34))
    def test_equal_and_undefined(self):
        for tr in ("absolute","percentile","expanding"):
            for p,k,d,e in events(np.ones(121),4,30,"weibull","strict",tr):
                self.assertEqual((k,d),(0,0)); self.assertTrue(np.isnan(e))
            for p,k,d,e in events(np.ones(121),4,30,"weibull","inclusive",tr):
                self.assertIn(k,(26,30)); self.assertEqual((d,e),(1,1))
    def test_no_future_dependency_in_trigger(self):
        x=Y.astype(float); y=x.copy(); y[91:]=-10000
        for tr in ("absolute","percentile","expanding"):
            self.assertEqual(list(events(x,4,30,"linear","inclusive",tr))[0][:3],list(events(y,4,30,"linear","inclusive",tr))[0][:3])
    def test_median_neutral(self):
        self.assertEqual(sign(np.median([0.75,1.25])),"0")
        self.assertEqual(sign(1+1e-14),"0"); self.assertEqual(sign(1+1e-9),"+")
        self.assertEqual(sign(np.nan),"U")

if __name__=="__main__":unittest.main()
