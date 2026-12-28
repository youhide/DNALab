import unittest,math
from pathlib import Path
import numpy as np,pandas as pd
from analyze import compare,HERE
class DegreeContextTests(unittest.TestCase):
    def test_no_crop(self):
        g={0:{1},1:{0,2},2:{1,3},3:{2}}
        r=compare(g,set(g))
        self.assertAlmostEqual(r[2],r[3]);self.assertAlmostEqual(r[4],0)
        self.assertAlmostEqual(r[5],0);self.assertAlmostEqual(r[10],0)
    def test_covariance_identity(self):
        g={0:{1},1:{0,2,3},2:{1,3},3:{1,2,4},4:{3,5},5:{4}}
        r=compare(g,{1,2,3,4})
        self.assertEqual(r[:2],(4,4))
        self.assertAlmostEqual(r[9],r[6]+r[7]-r[8])
        self.assertAlmostEqual(r[10],0)
        self.assertGreater(r[5],0)
    def test_empty(self):
        r=compare({0:{1},1:{0}},{0})
        self.assertEqual(len(r),12);self.assertTrue(math.isnan(r[2]))
    def test_matches_prior_observed(self):
        a=pd.read_csv(HERE/"results/degree-context.csv").query("scope=='largest_component'")
        b=pd.read_csv(HERE.parent/"010-degree-preserving-baseline/results/observed.csv").query("border_depth==1")
        q=a.merge(b,on=["group","image"],validate="one_to_one")
        self.assertEqual(len(q),38)
        np.testing.assert_allclose(q.induced_degree_r,q.assortativity,atol=1e-9)
        self.assertEqual(int(q.negative_to_positive.sum()),36)
        self.assertTrue((q.full_degree_r<0).all())
if __name__=="__main__":unittest.main()
