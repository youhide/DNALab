import unittest,tempfile
from pathlib import Path
import pandas as pd
from analyze import HERE,metadata,fetch,effects,GROUPS,TIMES
class AnalysisTests(unittest.TestCase):
    def test_matched_baseline(self):
        data=[];rows=[];cols=[]
        for g in GROUPS:
            for t in TIMES.values():
                for c in ("+y","-y"):
                    for r in (1,2):
                        cols.append(f"{g}-{t}-{c}-{r}");rows.append((g,t,c));data.append(7 if c=="+y" else 3)
        m=pd.DataFrame([data],columns=cols)
        md=pd.DataFrame(rows,columns=["genotype","minute","condition"],index=cols)
        e=effects(m,md);self.assertTrue((e==1).all().all())
    def test_bad_cache(self):
        with tempfile.TemporaryDirectory() as d:
            (Path(d)/"counts.csv").write_text("invalid")
            with self.assertRaisesRegex(ValueError,"checksum"):fetch(Path(d),True)
    def test_real_metadata(self):
        cache=HERE/".cache"
        if not (cache/"metadata.txt.gz").exists():self.skipTest("real inputs not fetched")
        p=fetch(cache,True);md=metadata(p["metadata.txt.gz"])
        self.assertEqual(len(md),48);self.assertTrue((md.groupby(["genotype","minute","condition"]).size()==2).all())
if __name__=="__main__":unittest.main()
