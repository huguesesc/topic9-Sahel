import unittest
import account as a

def obs(f,p,q=.25):
    return dict(kf=round(100*f), f=f,p0=p,q=q, **a.account(f,p,q))

class Accounting(unittest.TestCase):
    def test_noncausal_identity_for_positive_rates(self):
        v=a.account(.22,.11,.25)
        self.assertAlmostEqual(v['native'],2)
        self.assertAlmostEqual(v['denominator_term'],1.12)
        self.assertAlmostEqual(v['future_term']+v['denominator_term'],1)
    def test_positive_events_zero_denominator_not_infinite(self):
        v=a.account(.2,0,.25)
        self.assertIsNone(v['native']); self.assertAlmostEqual(v['nominal'],.8)
    def test_zero_over_zero_not_zero(self):
        self.assertIsNone(a.account(0,0,.25)['native'])
        self.assertEqual(a.account(0,.2,.25)['native'],0)
    def test_same_support_even_for_marginal_rates(self):
        d=a.summarize([obs(1.,0),obs(.2,.25),obs(0.,0)])
        self.assertEqual((d['n_total'],d['n_paired'],d['n_zero_zero']),(3,1,1))
        self.assertEqual(d['median_f'],.2)
    def test_ratio_median_not_ratio_of_medians(self):
        d=a.summarize([obs(.1,.02),obs(.2,.4),obs(.3,.15)])
        self.assertEqual(d['median_native'],2); self.assertAlmostEqual(d['ratio_of_medians'],4/3)
        self.assertEqual(d['n_native_to_nominal_above_to_below'],1)
        self.assertAlmostEqual(d['mean_future_term']+d['mean_denominator_term'],d['mean_native_minus_one'])
    def test_equality_not_sign_reversal(self):
        d=a.summarize([obs(.25,.2),obs(.2,.2)])
        self.assertEqual((d['n_reach_one'],d['n_leave_one']),(1,1))
        self.assertEqual(a.side(1.+.5e-10),0)
    def test_malformed_and_empty_cohort(self):
        with self.assertRaises(ValueError): a.account(-.1,.2,.25)
        with self.assertRaises(ValueError): a.summarize([obs(.1,0)])
    def test_pinned_input_and_partition(self):
        rows,gs=a.extract()
        self.assertEqual((len(rows),len(gs),sum(g['primary'] for g in gs)),(900,60,18))
        for g in gs:
            self.assertEqual(g['n_paired']+g['n_zero_p'],g['n_total'])
            for k in ('native','nominal'):
                self.assertEqual(sum(g[f'n_{k}_{c}'] for c in ('above','below','at')),g['n_paired'])
if __name__=='__main__': unittest.main()
