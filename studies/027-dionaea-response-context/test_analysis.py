import unittest,numpy as np,pandas as pd
from analyze import bh,validate,top_ids
class Tests(unittest.TestCase):
    def test_bh(self):
        np.testing.assert_allclose(bh([.04,.01,.03,1]),[.05333333333333334,.04,.05333333333333334,1])
    def test_invalid_p(self):
        for p in ([1.1],[-.1],[float("nan")],[]): 
            with self.assertRaises(ValueError):bh(p)
    def test_duplicate(self):
        d=pd.DataFrame(dict(target_id=["a","a"],pval=[.1,.4],qval=[.2,.4],test_stat=[1,0]))
        with self.assertRaises(ValueError):validate(d)
    def test_nonpositive(self):
        d=pd.DataFrame(dict(target_id=["a","b"],pval=[.01,1],qval=[.02,1],test_stat=[1,-.1]))
        self.assertEqual(validate(d)["negative_stat"],1)
        d.loc[1,"pval"]=.5
        with self.assertRaises(ValueError):validate(d)
    def test_rank_tie(self):
        d=pd.DataFrame(dict(target_id=["b","a","c"],pval=[.01,.01,.05]))
        self.assertEqual(top_ids(d,"pval",1),({"a"},True))
if __name__=="__main__":unittest.main()
