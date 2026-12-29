import unittest
import numpy as np
from analyze import decode, audit, correlation

class TestAudit(unittest.TestCase):
    def test_decode_padding_and_id_mapping(self):
        p=np.array([[3,2,0,0],[1,0,0,0],[2,1,0,0]])
        a=np.array([[1,2,0],[3,2,0],[2,1,3]])
        xyz,e=decode(p,a)
        self.assertEqual(sorted(map(tuple,np.sort(e,axis=1))),[(0,2),(1,2)])
        self.assertEqual(xyz.shape,(3,3))
    def test_nonreciprocal_fails(self):
        with self.assertRaises(ValueError):
            decode([[1,0,0,0],[2,1,0,0]],[[1,2],[2,0]])
    def test_self_duplicate_invalid_fail(self):
        p=[[1,0,0,0],[2,1,0,0]]
        for a in ([[1,1,0],[2,0,0]],[[1,2,2],[2,1,0]],[[1,3,0],[2,1,0]]):
            with self.assertRaises(ValueError):decode(p,a)
    def test_constant_undefined(self):
        self.assertTrue(np.isnan(correlation(np.array([[0,1]]),np.array([1,1]))))
    def test_halo_and_guard_exact(self):
        xyz=np.array([[i,0,0] for i in range(12)])
        e=np.array([(i,i+1) for i in range(11)]+[(4,6),(5,7),(3,5)])
        result=audit(xyz,e,0,.75)
        self.assertGreater(result["halo_cells"],0)
        self.assertEqual(result["source_r"],result["halo_r"])
        self.assertEqual(result["guard_source_r"],result["guard_crop_r"])

if __name__=="__main__":unittest.main()
