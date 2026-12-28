import unittest
import numpy as np
import json
from analyze import HERE,fetch,bh,welch,primary,compartment
class HostTests(unittest.TestCase):
    def test_bh(self):
        np.testing.assert_allclose(bh([.04,.01,.03]),[.04,.03,.04])
    def test_welch_direction(self):
        d,lo,hi,p=welch([1,2,3,4],[5,6,7,8])
        self.assertAlmostEqual(d,4);self.assertGreater(lo,0);self.assertLess(p,.05)
    def test_verified_primary(self):
        c=fetch(HERE,False);panels=json.loads((HERE/"panels.json").read_text())
        p,g,m=primary(c,panels)
        self.assertEqual(len(g),21);self.assertEqual(len(p),4)
        self.assertEqual(list(p.q<.05),[True,True,False,True])
        self.assertNotIn("CD68",m)
    def test_compartment_aggregation(self):
        c=fetch(HERE,False);panels=json.loads((HERE/"panels.json").read_text())
        _,_,m=primary(c,panels);z,qc=compartment(c,panels,m)
        self.assertEqual(len(z),12);self.assertTrue((z.low_subjects==5).all());self.assertTrue((z.high_subjects==4).all())
        self.assertEqual(qc["age"],1);self.assertEqual(qc["ishak fibrosis"],0)
        self.assertLess(z.iloc[0].difference,0)
if __name__=="__main__":unittest.main()
