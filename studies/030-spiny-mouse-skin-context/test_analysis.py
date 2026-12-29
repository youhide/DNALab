import unittest
import numpy as np
from analyze import proportions,median_ratio,distance
class Test(unittest.TestCase):
    def test_proportions(self):
        np.testing.assert_allclose(proportions(np.array([[1.,2.],[3.,6.]])),[[.25,.25],[.75,.75]])
    def test_zero(self):
        with self.assertRaises(ValueError):proportions(np.array([[0.,1.]]))
    def test_ratio(self):
        x=np.array([[2.,4.],[6.,12.]])
        m=median_ratio(x);np.testing.assert_allclose(m[:,0],m[:,1])
    def test_no_reference(self):
        with self.assertRaises(ValueError):median_ratio(np.array([[0.,1.],[1.,0.]]))
    def test_distances(self):
        for m in ("js","hellinger","log_cpm","median_ratio_log"):
            self.assertAlmostEqual(distance(np.array([.2,.8]),np.array([.2,.8]),m),0)
    def test_disjoint(self):
        for m in ("js","hellinger"):
            self.assertAlmostEqual(distance(np.array([1.,0]),np.array([0.,1]),m),1)
if __name__=="__main__":unittest.main()
