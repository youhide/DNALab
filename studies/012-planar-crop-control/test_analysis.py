import unittest
import numpy as np
from analyze import planar_graph,crop,guarded_nodes,edge_corr,paired_interval
class PlanarCropTests(unittest.TestCase):
    def test_reproducible(self):
        a,g,h=planar_graph("uniform",5);b,q,k=planar_graph("uniform",5)
        np.testing.assert_array_equal(a,b);self.assertEqual(g,q);self.assertEqual(h,k)
        self.assertEqual(len(g),2500)
    def test_halo_and_guard(self):
        a,g,h=planar_graph("jittered",9);roi=crop(a,.6,.6)
        self.assertFalse(roi&h)
        halo=roi|{v for u in roi for v in g[u]}
        self.assertAlmostEqual(edge_corr(g,roi),edge_corr(g,roi,halo),places=12)
        guard=guarded_nodes(g,roi)
        self.assertLess(len(guard),len(roi))
        self.assertAlmostEqual(edge_corr(g,guard),edge_corr(g,guard,roi),places=12)
    def test_equal_area(self):
        self.assertAlmostEqual(.8*.8,1.6*.4)
    def test_bootstrap_repeatable(self):
        x=np.linspace(.1,.5,40)
        self.assertEqual(paired_interval(x),paired_interval(x))
if __name__=="__main__":unittest.main()
