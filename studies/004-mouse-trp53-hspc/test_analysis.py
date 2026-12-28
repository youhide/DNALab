import unittest,tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from analyze import HERE,fetch,metadata,counts_from_tar,summarize,GROUPS
class Tests(unittest.TestCase):
    def test_difference_of_differences(self):
        cols=[];m=[];v=[]
        for (g,c),mean in zip(GROUPS,[1,5,2,3],strict=True):
            for r,offset in enumerate([-1,0,1]):
                cols.append(f"{g}-{c}-{r}");m.append((g,c));v.append(mean+offset)
        md=pd.DataFrame(m,columns=["genotype","condition"],index=cols)
        s=summarize(pd.DataFrame([v],columns=cols),md).iloc[0]
        self.assertEqual(s.WT_response,4)
        self.assertEqual(s.KO_response,1)
        self.assertEqual(s.interaction_WT_minus_KO,3)
        self.assertAlmostEqual((s.approx_ci_high+s.approx_ci_low)/2,3)
        self.assertGreater(s.approx_ci_high-s.approx_ci_low,0)
    def test_missing_replicates(self):
        md=pd.DataFrame({"genotype":["WT"],"condition":["UT"]},index=["a"])
        with self.assertRaises(ValueError):summarize(pd.DataFrame({"a":[1]}),md)
    def test_hash(self):
        with tempfile.TemporaryDirectory() as d:
            (Path(d)/"counts.tar").write_bytes(b"bad")
            with self.assertRaisesRegex(ValueError,"checksum"):fetch(Path(d),True)
    def test_real_input(self):
        cache=HERE/".cache"
        if not (cache/"counts.tar").exists():self.skipTest("data not downloaded")
        p=fetch(cache,True);md=metadata(p["metadata.txt.gz"]);x=counts_from_tar(p["counts.tar"],md)
        self.assertEqual(x.shape,(23366,12));self.assertTrue((md.groupby(["genotype","condition"]).size()==3).all())
        self.assertTrue(np.isfinite(x.to_numpy()).all())
if __name__=="__main__":unittest.main()
