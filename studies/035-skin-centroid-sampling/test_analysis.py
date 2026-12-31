import unittest
import numpy as np
from analyze import components,pairwise_u,audit

class AuditTests(unittest.TestCase):
    def setUp(self):
        self.x=np.array([[1.,2.,3.],[2.,4.,1.],[3.,1.,2.]])
        self.b=np.array([[0.,1.,2.],[2.,1.,3.]])
    def test_decomposition(self):
        m,c,u,v=components(self.x,self.b)
        self.assertAlmostEqual(m,c+v)
    def test_u_identity_unequal_sizes(self):
        self.assertAlmostEqual(components(self.x,self.b)[2],pairwise_u(self.x,self.b),places=12)
    def test_negative_is_not_clipped(self):
        z=np.array([[0.,1.],[2.,-1.]])
        self.assertLess(components(z,z)[2],0)
    def test_constant_groups(self):
        a=np.repeat([[2.,3.]],3,axis=0)
        b=np.repeat([[0.,1.]],2,axis=0)
        np.testing.assert_allclose(components(a,b),[4,4,4,0])
    def test_translation_and_feature_permutation(self):
        np.testing.assert_allclose(components(self.x,self.b),components(self.x[:,::-1]+4,self.b[:,::-1]+4))
    def test_shared_reference_cancels(self):
        a=self.x+1;c=self.x*.5
        aa=components(a,self.b);cc=components(c,self.b)
        self.assertAlmostEqual(cc[2]-aa[2],cc[1]-aa[1]-(cc[3]-aa[3])/(len(a)-1))
    def test_reject_small_group(self):
        with self.assertRaises(ValueError): components(self.x[:1],self.b)
    def test_reject_nan(self):
        with self.assertRaises(ValueError): components(self.x*np.nan,self.b)
    def test_exhaustive_omissions(self):
        g={s:{0:self.x,7:self.x+3,14:self.x+1} for s in ("Aco","Mus")}
        for r in audit("toy","fixed",g):
            self.assertEqual(r["omission_count"],27)
            for v in r["omissions"].values():
                self.assertEqual(v["negative"]+v["zero"]+v["positive"],27)
            self.assertEqual(r["omissions"]["adjusted_ms"]["negative"],27)
    def test_explicit_pairwise_monte_carlo(self):
        rng=np.random.default_rng(35)
        for n in (2,3,5):
            for m in (2,4,6):
                x=rng.normal(size=(n,20));b=rng.normal(size=(m,20))
                self.assertAlmostEqual(components(x,b)[2],pairwise_u(x,b),places=12)

if __name__=="__main__": unittest.main()
