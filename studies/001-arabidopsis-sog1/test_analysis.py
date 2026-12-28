import unittest
from pathlib import Path
import tempfile
import numpy as np
import pandas as pd
from analyze import normalize, effects, load_metadata, fetch, HERE

class AnalysisTests(unittest.TestCase):
    def test_library_scaling(self):
        counts=pd.DataFrame({"a":[10,20,40],"b":[20,40,80]})
        normalized,factors,n=normalize(counts)
        np.testing.assert_allclose(normalized.a,normalized.b)
        self.assertAlmostEqual(factors.b/factors.a,2)
        self.assertEqual(n,3)
    def test_invalid_counts(self):
        for values in ([-1,4],[1.5,4],[float("nan"),4],[0,0]):
            with self.subTest(values=values):
                with self.assertRaises(ValueError):
                    normalize(pd.DataFrame({"a":values,"b":[1,2]}))
    def test_metadata_complete(self):
        fn=HERE/".cache"/"metadata.txt.gz"
        if not fn.exists():
            self.skipTest("Real metadata cache not downloaded")
        md=load_metadata(fn)
        self.assertEqual(len(md),36)
        self.assertTrue((md.groupby(["genotype","minute"]).size()==2).all())
    def test_bad_cache_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            (Path(d)/"counts.csv").write_text("wrong bytes")
            with self.assertRaisesRegex(ValueError,"SHA-256"):
                fetch(Path(d),True)
    def test_baselines_and_sign(self):
        columns=[]; rows=[]; data=[]
        from analyze import GROUPS,TIMES
        for g in GROUPS:
            for t in TIMES.values():
                for rep in [1,2]:
                    columns.append(f"{g}-{t}-{rep}"); rows.append((g,t,rep))
                    data.append((7 if t and g=="wt" else 3))
        counts=pd.DataFrame([data],columns=columns,index=["gene"])
        metadata=pd.DataFrame(rows,columns=["genotype","minute","replicate"],index=columns)
        e=effects(counts,metadata)
        self.assertEqual(e["wt",0].iloc[0],0)
        self.assertEqual(e["sog1-1",0].iloc[0],0)
        self.assertAlmostEqual(e["wt",90].iloc[0],1)
        self.assertEqual(e["sog1-1",90].iloc[0],0)

if __name__=="__main__":
    unittest.main()
