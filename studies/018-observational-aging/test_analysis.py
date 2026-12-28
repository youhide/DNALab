import unittest,numpy as np,pandas as pd
from analyze import HERE,host,rnaseq,array_data,hc3,normalize
class AgingTests(unittest.TestCase):
    def test_hc3_coefficient(self):
        x=np.arange(12,dtype=float);s=np.arange(12)%2==0
        y=2+3*x+.7*s+np.array([-.1,.1,.2,-.2]*3)
        b,lo,hi,p=hc3(y,x,s)
        self.assertAlmostEqual(b,3,places=2);self.assertTrue(lo<3<hi);self.assertLess(p,.001)
    def test_source_dimensions(self):
        c=host.fetch(HERE,False);full,x,age,s=rnaseq(c)
        self.assertEqual(len(age),53);self.assertEqual(full.shape[1],53)
        a,age,s=array_data(c,"gse38718");self.assertEqual(len(age),22)
        a,age,s=array_data(c,"gse5086");self.assertEqual(len(age),62);self.assertGreaterEqual(age.min(),20)
    def test_scaling(self):
        x=pd.DataFrame([[10,20],[100,200]])
        np.testing.assert_allclose(normalize(x,x,"cpm").iloc[:,0],normalize(x,x,"cpm").iloc[:,1])
        np.testing.assert_allclose(normalize(x,x,"median").iloc[:,0],normalize(x,x,"median").iloc[:,1])
    def test_saved_results(self):
        r=pd.read_csv(HERE/"results/age-associations.csv");p=r[r.variant=="sex_adjusted"]
        self.assertEqual(len(p),9);self.assertTrue((p.q>=.05).all())
        self.assertTrue((p[p["set"]=="Respiratory electron transport"].beta_z<0).all())
if __name__=="__main__":unittest.main()
