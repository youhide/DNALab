import unittest
import numpy as np
from scipy.sparse import csc_matrix
from analyze import normalize,profiles,dist
class Tests(unittest.TestCase):
    def test_normalize(self):
        np.testing.assert_allclose(normalize([1,3]),[.25,.75])
    def test_invalid(self):
        for x in ([0,0],[-1,2],[np.nan,2]):
            with self.assertRaises(ValueError):normalize(x)
    def test_equal_weight(self):
        m=csc_matrix([[9,0],[0,1]])
        a,b=profiles(m,np.ones(2,dtype=bool))
        np.testing.assert_allclose(a,[.9,.1]);np.testing.assert_allclose(b,[.5,.5])
    def test_identical(self):
        self.assertAlmostEqual(dist([.2,.8],[.2,.8])["js"],0)
    def test_disjoint(self):
        d=dist([1,0],[0,1])
        self.assertAlmostEqual(d["js"],1);self.assertAlmostEqual(d["hellinger"],1)
    def test_empty(self):
        with self.assertRaises(ValueError):profiles(csc_matrix([[1,2]]),np.zeros(2,dtype=bool))
if __name__=="__main__":unittest.main()
