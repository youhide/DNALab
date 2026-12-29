import unittest
from fractions import Fraction as F
import numpy as np
from analyze import bh,split,scale,longest,area,cycle,evidence
class TestAudit(unittest.TestCase):
    def test_counts(self):
        self.assertEqual(sum(x["hollow_cells"]+x["ridge_cells"] for x in evidence()),243)
    def test_bh(self):
        np.testing.assert_allclose(bh([.01,.02,.8]),[.03,.03,.8])
    def test_axis_inference(self):
        for r in (F(3,4),F(1),F(5,4)):
            for a in "xy":
                self.assertEqual(longest(scale((F(0),F(0),r,F(1)),a)),a)
    def test_equal_endpoint(self):
        for a in "xy":
            c=((F(0),F(0),F(3,4),F(1)),)
            am,bm,end=cycle(c,a)
            self.assertEqual(len(am),2);self.assertEqual(len(bm),1)
            self.assertEqual(area(bm[0])/area(am[0]),4)
            self.assertEqual(len(end),2)
    def test_noncommutation_outside_scope(self):
        with self.assertRaises(AssertionError):
            cycle(((F(0),F(0),F(3),F(1)),),"y")
if __name__=="__main__":unittest.main()
