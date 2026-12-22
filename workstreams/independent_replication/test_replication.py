import unittest
import numpy as np
import shapely as sh
from replicate import ev,q,pool,weighted_pool,holm,gridweights,weighted

class Rules(unittest.TestCase):
    def test_weibull(self):
        self.assertAlmostEqual(q(np.arange(1.,11.),4),2.75)
    def test_strict_tie(self):
        e,_=ev(np.arange(40),np.ones((40,1)),4,'absolute',(0,33),0)
        self.assertEqual(e.sum(),0)
    def test_moving_no_lookahead(self):
        y=np.arange(40);x=y.astype(float)[:,None];x[35]=0
        for kind in ('rolling','expanding'):
            a,p=ev(y,x,4,kind,(0,33),0)
            self.assertTrue(np.isnan(a[:30]).all());self.assertEqual(a[35,0],1);self.assertEqual(a[34,0],0)
            if kind=='expanding':self.assertAlmostEqual(p[35,0],8/35)
    def test_holm_monotone_sorted_and_inverse_order(self):
        np.testing.assert_allclose(holm([.04,.001,.026]),[.052,.003,.052])
    def test_pool_independence_and_shared_events(self):
        from itertools import product
        a=np.array(list(product([0.,1.],repeat=3)))
        self.assertAlmostEqual(pool(a)['VR'],1);self.assertAlmostEqual(pool(a)['p2_ind'],.5)
        b=np.repeat(a[:,0:1],3,axis=1)
        self.assertAlmostEqual(pool(b)['VR'],3);self.assertAlmostEqual(weighted_pool(b,np.ones(3)/3)['p_half'],.5)
    def test_overlap_and_missing(self):
        coords=np.arange(3.);g=sh.box(.1,.1,1.2,.9)
        w=next(gridweights(coords,coords,[g]));self.assertAlmostEqual(w.sum(),1);self.assertGreater(np.count_nonzero(w),1)
        x=np.ones((1,3,3));x[:,0,0]=np.nan
        self.assertAlmostEqual(weighted(x,w)[0],1)
if __name__=='__main__':unittest.main()
