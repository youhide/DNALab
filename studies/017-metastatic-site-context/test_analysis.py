import unittest,json,numpy as np
from analyze import HERE,host,data,scores,summarize
class SiteTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x,cls.labels=data(host.fetch(HERE,False));cls.p=json.loads((HERE/"panels.json").read_text())
    def test_group_selection(self):
        self.assertEqual(self.x.shape[1],270);self.assertEqual([len(v) for v in self.labels.values()],[46,145,27,25,19,8])
    def test_difference_identity(self):
        s,n=scores(self.x,self.labels,self.p,"pooled");q,r=summarize(s,self.labels,n,"pooled")
        np.testing.assert_allclose(r.context_difference,r.met_minus_local_normal-r.primary_minus_normal_pancreas)
        self.assertEqual(len(q),24);self.assertEqual(len(r),8)
    def test_liver_counterexample(self):
        for mode in ("pooled","equal_group"):
            s,n=scores(self.x,self.labels,self.p,mode);_,r=summarize(s,self.labels,n,mode)
            z=r[(r.panel=="Hepatocyte-associated")&(r.site=="liver")].iloc[0]
            self.assertGreater(z.met_minus_primary,0);self.assertLess(z.context_difference,0);self.assertLess(z.leave_one_out_max,0)
    def test_lung_sensitivity(self):
        s,n=scores(self.x,self.labels,self.p,"pooled");_,r=summarize(s,self.labels,n,"pooled")
        z=r[(r.panel=="Pulmonary epithelial-associated")&(r.site=="lung")].iloc[0]
        self.assertGreater(z.met_minus_primary,0);self.assertLess(z.context_difference,0);self.assertGreater(z.leave_one_out_max,0)
if __name__=="__main__":unittest.main()
