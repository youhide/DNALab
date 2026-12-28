import tempfile
import unittest
from pathlib import Path
import pandas as pd
from analyze import collapse,differences,fetch,load_expression,load_annotation,HERE,PAIRS

class TestAnalysis(unittest.TestCase):
    def test_collapse_and_probe_disagreement(self):
        m=pd.DataFrame({"s":[1.,3.,9.]},index=[1,2,3])
        a=pd.DataFrame({"Gene ID":["12","12","34"],"Gene symbol":["ABC","XYZ","DEF"]},index=[1,2,3])
        v,n,s,j=collapse(m,a)
        self.assertEqual(v.loc["12","s"],2)
        self.assertEqual(n.loc["12"],2)
        self.assertEqual(s.loc["12"],"")
        self.assertEqual(s.loc["34"],"DEF")
    def test_pair_sign(self):
        cols={}
        for line,(wt,null) in PAIRS.items():
            cols[wt]=[-2,1]
            cols[null]=[-1,-3]
        result=differences(pd.DataFrame(cols))
        self.assertTrue((result.iloc[0]==1).all())
        self.assertTrue((result.iloc[1]==-4).all())
    def test_checksum(self):
        with tempfile.TemporaryDirectory() as d:
            (Path(d)/"expression.txt.gz").write_bytes(b"bad")
            with self.assertRaisesRegex(ValueError,"checksum"):
                fetch(Path(d),True)
    def test_real_input(self):
        cache=HERE/".cache"
        if not (cache/"expression.txt.gz").exists():
            self.skipTest("real data not downloaded")
        p=fetch(cache,True)
        x,md=load_expression(p["expression.txt.gz"])
        a=load_annotation(p["annotation.txt.gz"])
        v,n,s,j=collapse(x,a)
        self.assertEqual(x.shape,(45015,13))
        self.assertEqual(len(v),19200)
        self.assertEqual(s.loc["5347"],"PLK1")
        self.assertEqual(n.loc["5347"],2)
        self.assertTrue((differences(v).loc["5347"]>0).all())

if __name__=="__main__":
    unittest.main()
