import unittest
import numpy as np
import pandas as pd
from analyze import compare,decode_ids

class TestDepthAudit(unittest.TestCase):
    def test_recovered_incident_context_includes_both_apical_endpoints(self):
        apical={(0,1),(1,2),(2,3),(3,4),(1,3)}
        full=apical|{(0,3),(1,5),(5,6)}
        q=compare(apical,full,{0,1,2,3,4},7)
        self.assertEqual(q["extra_both_apical"],1)
        self.assertEqual(q["extra_cross_apical"],1)
        self.assertEqual(q["extra_neither_apical"],1)
        self.assertEqual(q["extra_incident_fixed_endpoints"],2)
        self.assertEqual(q["outside_only_endpoint_mismatches"],2)
        self.assertEqual(q["cumulative_r_on_apical_edges"],q["incident_recovery_r"])
    def test_baseline_same_edge(self):
        e={(0,1),(1,2),(2,3),(1,3)}
        q=compare(e,e,{0,1,2,3},4)
        self.assertEqual(q["delta_depth_minus_apical"],0)
        self.assertEqual(q["extra_edges"],0)
    def test_reject_missing_apical_edge(self):
        with self.assertRaises(ValueError): compare({(0,1)},set(),{0,1},2)
    def test_preserve_ids_across_missing_cells(self):
        geom=pd.DataFrame(dict(label=[0,1,2,3],area=[2,0,4,4],centroid_x=[1,np.nan,4,5],centroid_y=[1,np.nan,4,5]))
        matrix=np.array([[0,0,.5,0],[0,0,0,0],[.9,0,0,.3],[0,0,.4,0]])
        e,ids=decode_ids(matrix,geom)
        self.assertEqual(e,{(0,2),(2,3)})
        self.assertEqual(ids,{0,2,3})
    def test_reject_wrong_order_or_bounds(self):
        with self.assertRaises(ValueError): compare({(0,1)},{(0,1),(2,1)},{0,1},3)

if __name__=="__main__":unittest.main()
