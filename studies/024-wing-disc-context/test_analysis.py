import unittest
import numpy as np
import pandas as pd
from analyze import choose_layer, decode, load_audit

def geom():
    return pd.DataFrame(dict(label=[2,0,1],area=[0,3,4],centroid_x=[np.nan,1,2],centroid_y=[np.nan,2,4]))

class TestWingAudit(unittest.TestCase):
    def test_sheet_choice(self):
        self.assertEqual(choose_layer(5,.3,80),17)
        self.assertEqual(choose_layer(10,.5,50),20)
        self.assertEqual(choose_layer(.75,.5,50),1)
    def test_decode_directed_weights_recipient_support(self):
        xyz,e=decode([[0,.1,0],[.3,0,0],[0,0,0]],geom())
        np.testing.assert_equal(xyz,[[1,2,0],[2,4,0]])
        np.testing.assert_equal(e,[[0,1]])
    def test_invalid_support(self):
        for matrix in ([[0,.2,0],[0,0,0],[0,0,0]],[[0,.2,.3],[.1,0,0],[.3,0,0]],[[1,0,0],[0,0,0],[0,0,0]]):
            with self.assertRaises(ValueError): decode(matrix,geom())
    def test_label_fail_closed(self):
        g=geom();g.loc[0,"label"]=0
        with self.assertRaises(ValueError):decode(np.zeros((3,3)),g)
    def test_reuses_exact_halo(self):
        audit=load_audit()
        xyz=np.array([[i,0,0] for i in range(12)])
        edges=np.array([(i,i+1) for i in range(11)]+[(4,6),(5,7),(3,5)])
        row=audit(xyz,edges,0,.75)
        self.assertGreater(row["halo_cells"],0)
        self.assertEqual(row["source_r"],row["halo_r"])
if __name__=="__main__":unittest.main()
