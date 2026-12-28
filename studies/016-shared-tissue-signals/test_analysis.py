import unittest,numpy as np,pandas as pd,json
from analyze import HERE,host,curated,score,rnacpm
class SharedTests(unittest.TestCase):
    def test_pathway_source(self):
        c=host.fetch(HERE,False);s=curated(c/"reactome.tsv")
        self.assertEqual(len(s["ECM organization"]),321)
        self.assertEqual(len(s["Innate immune system"]),1145)
    def test_score_standardization(self):
        x=pd.DataFrame([[1,2,3],[3,5,7]],index=["a","b"])
        z=score(x,{"set":{"a","b"}})
        np.testing.assert_allclose(z.to_numpy(),[[-1,0,1]])
    def test_rna_scaling(self):
        x=pd.DataFrame([[10,20],[100,200]])
        np.testing.assert_allclose(rnacpm(x,"cpm").iloc[:,0],rnacpm(x,"cpm").iloc[:,1])
        np.testing.assert_allclose(rnacpm(x,"median").iloc[:,0],rnacpm(x,"median").iloc[:,1])
    def test_saved_counterexample(self):
        d=pd.read_csv(HERE/"results/cohort-scores.csv");p=d[d.variant=="primary"];self.assertEqual(len(p),21);self.assertEqual(p.p.notna().sum(),12)
        z=d[d.cohort_contrast.str.contains("GSE276114 CVH") & (d["set"]=="Innate immune system")]
        self.assertLess(z[z.variant=="primary"].delta_z.iloc[0],0)
        self.assertGreater(z[z.variant=="median_ratio_normalization"].delta_z.iloc[0],0)
        self.assertTrue(d[d.cohort_contrast.str.contains("GSE6764")].p.isna().all())
if __name__=="__main__":unittest.main()
