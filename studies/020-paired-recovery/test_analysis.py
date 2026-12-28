import unittest,numpy as np,pandas as pd
from analyze import HERE,host,hcv,masld,rnascale
class RecoveryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c=host.fetch(HERE,False)
    def test_verified_hcv_pairs(self):
        x,p=hcv(self.c);self.assertEqual(len(p),9);self.assertEqual(len({a for q in p for a in q}),18)
        self.assertEqual(x.shape[1],18)
    def test_year_one_metadata_conflict(self):
        full,x,p,g,q=masld(self.c)
        self.assertEqual(len(p),19);self.assertEqual(len({a for q in p for a in q}),38)
        self.assertEqual(q["post_label_improved"],7);self.assertEqual(q["post_label_not_improved"],12)
        self.assertEqual(q["drugA_coded_pairs"],9);self.assertEqual(q["placebo_coded_pairs"],10)
        self.assertNotEqual(q["series_summary_improved"],q["post_label_improved"])
    def test_scaling(self):
        x=pd.DataFrame([[10,20],[100,200]])
        np.testing.assert_allclose(rnascale(x,x,"cpm").iloc[:,0],rnascale(x,x,"cpm").iloc[:,1])
        np.testing.assert_allclose(rnascale(x,x,"median").iloc[:,0],rnascale(x,x,"median").iloc[:,1])
    def test_results_boundaries(self):
        r=pd.read_csv(HERE/"results/paired-scores.csv");h=r[r.source.str.startswith("HCV")]
        self.assertEqual(len(h),6);self.assertTrue((h.q>=.05).all())
        b=r[r.source.str.startswith("Nonviral")];self.assertTrue(b.sign_flip_p.isna().all())
        m=b[(b.subset=="all_pairs")&(b["set"]=="ECM organization")]
        self.assertLess(m[m.variant=="primary"].delta_z.iloc[0],0)
        self.assertGreater(m[m.variant=="median_ratio"].delta_z.iloc[0],0)
if __name__=="__main__":unittest.main()
