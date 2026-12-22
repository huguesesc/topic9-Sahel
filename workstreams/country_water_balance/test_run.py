import unittest
import numpy as np
from datetime import date
from run import day0,bucket,flagscores,tabulate,weights,spans
class Tests(unittest.TestCase):
 def test_dates_and_wrap(self):
    self.assertEqual(day0(1984),day0(1983)+1)
    self.assertEqual(date(2025,10,7).toordinal()-date(2025,6,24).toordinal()+1,106)
    r,g=weights(); ranges=list(spans(r))
    for rec in r:
        self.assertEqual(sum(l<=rec['iy']<=h and a<=rec['ix']<=b for l,h,a,b in ranges),1)
        self.assertAlmostEqual(89.75-.5*rec['iy'],rec['lat'])
        self.assertAlmostEqual((.25+.5*rec['ix']+180)%360-180,rec['lon'])
 def test_timing_and_aggregation(self):
    z=np.zeros((1,92,2));z[0,0,0]=460;z[0,:,1]=5
    a=bucket(z,60)
    self.assertTrue(a[0,0]<a[0,1]);self.assertEqual(z[0,:,0].sum(),z[0,:,1].sum())
    self.assertGreater(abs(a.mean()-bucket(z.mean(2,keepdims=True),60)[0,0]),1)
    self.assertTrue(np.all((a>=0)&(a<=100)))
 def test_lt_and_holdout(self):
    a=np.array([2,2,2,3,1]);years=np.array([1981,1982,1983,2011,2012])
    q,flags,ct,et=flagscores(a,years,1/3);self.assertEqual((q,ct,et),(2,3,0));self.assertEqual(flags.tolist(),[False,True])
    row=tabulate({},'x',(q,flags,0,0),(q,~flags,0,0),years);self.assertEqual(row['a_only_years'],'2012');self.assertEqual(row['b_only_years'],'2011')
if __name__=='__main__':unittest.main()
