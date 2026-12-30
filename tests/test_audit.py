import unittest
import pandas as pd
from bbbtransfer.audit import audit,gaps,decompose
class TestAudit(unittest.TestCase):
    def setUp(self):
        self.d=pd.DataFrame([(str(i),('case' if i<3 else 'control'),m,l,h)
             for m in ['rank','z'] for i,(l,h) in enumerate([(1,-2),(2,-4),(3,-3),(-1,0),(0,1),(1,-1)])],
             columns=['sample','group','method','L','G'])
    def test_root(self):
        t=audit(self.d,.9)
        self.assertAlmostEqual(t['effects'].alpha_star.iloc[0],.6)
        self.assertTrue(t['effects'].flip.all())
        self.assertEqual(len(t['omissions']),12)
        self.assertEqual(len(t['paths']),202)
    def test_identity(self):
        for r in audit(self.d,.9)['effects'].itertuples():
            self.assertAlmostEqual(r.mean_term+r.sd_term,r.change_abs_g)
    def test_gaps(self):
        self.assertEqual(gaps(0,1,1,0)['symmetric_gain'],-1)
        self.assertEqual(gaps(0,1,2,3)['symmetric_gain'],0)
    def test_mismatch(self):
        for d in [self.d.iloc[1:],pd.concat([self.d,self.d.iloc[:1]]),self.d.assign(group='case')]:
            with self.assertRaises(ValueError):audit(d,.9)
    def test_range(self):
        with self.assertRaises(ValueError):audit(self.d,1.1)
    def test_zero(self):
        with self.assertRaises(ValueError):decompose([[0,0]]*3,[[1,1]]*2,.2)
