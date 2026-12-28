import unittest,json,numpy as np
from analyze import HERE,host,load,paired,summarize
class PairedTests(unittest.TestCase):
    def test_pair_difference(self):
        d,lo,hi,p=paired([1,2,3,4])
        self.assertAlmostEqual(d,2.5);self.assertGreater(lo,0);self.assertLess(p,.05)
    @classmethod
    def setUpClass(cls):
        c=host.fetch(HERE,False);cls.panels=json.loads((HERE/"panels.json").read_text())
        cls.a,ai,_,cls.an=load(c,"gse28735",cls.panels)
        cls.b,bi,_,cls.bn=load(c,"gse15471",cls.panels)
        cls.common={k:[g for g in gs if g in ai and g in bi and ai[g]==bi[g]] for k,gs in cls.panels.items()}
        cls.genes=[g for gs in cls.common.values() for g in gs]
    def test_pairs_and_overlap(self):
        self.assertEqual(len(self.an),45);self.assertEqual(len(self.bn),36)
        self.assertEqual(self.a.shape[1],90);self.assertEqual(self.b.shape[1],72)
        self.assertEqual(len(self.genes),16)
    def test_primary(self):
        p,g=summarize(self.a.loc[self.genes],self.an,self.common,True)
        self.assertEqual(list(p.q<.05),[True,False,True,True]);self.assertEqual(len(g),16)
    def test_external(self):
        p,g=summarize(self.b.loc[self.genes],self.bn,self.common,False)
        self.assertTrue(p.p.isna().all())
        self.assertTrue((np.sign(p.leave_one_out_min)==np.sign(p.leave_one_out_max)).all())
        self.assertEqual(list(np.sign(p.delta_z)),[1,1,1,-1])
if __name__=="__main__":unittest.main()
