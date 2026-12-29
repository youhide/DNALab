import unittest
import numpy as np
from scipy.sparse import csc_matrix
from analyze import normalize, profiles, dist, align, feature_ids
import io

class AggregateTests(unittest.TestCase):
    def test_barcode_weighting(self):
        a,b=profiles(csc_matrix([[90,0],[10,1]]),[True,True])
        np.testing.assert_allclose(a,[90/101,11/101])
        np.testing.assert_allclose(b,[.45,.55])
    def test_distance_endpoints(self):
        self.assertEqual(dist(np.array([1,0]),np.array([1,0])),{'js':0.0,'hellinger':0.0})
        for v in dist(np.array([1,0]),np.array([0,1])).values(): self.assertAlmostEqual(v,1)
    def test_align(self):
        np.testing.assert_allclose(align(['z','a','b'],np.array([10,3,7]),['a','b']),[.3,.7])
    def test_invalid(self):
        with self.assertRaises(ValueError): normalize([0,0])
        with self.assertRaises(ValueError): feature_ids(io.BytesIO(b'a\tA\na\tA\n'))
    def test_empty_profile(self):
        with self.assertRaises(ValueError): profiles(csc_matrix([[0,0],[0,1]]),[True,True])

if __name__=='__main__':unittest.main()
