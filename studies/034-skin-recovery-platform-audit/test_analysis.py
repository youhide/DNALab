import json
import os
import tempfile
import unittest
from pathlib import Path
import numpy as np
from analyze import ROOT, load, distance, decompose, audit, METRICS

class MathTests(unittest.TestCase):
    def test_identical(self):
        a=np.array([[1.,2.,3.],[1.,2.,3.]])
        for k in METRICS:
            self.assertAlmostEqual(distance(a[0],a,k),0)
    def test_known_rms_and_mae(self):
        b=np.array([[0.,1.,2.],[2.,3.,4.]])
        y=np.array([2.,4.,6.])
        self.assertAlmostEqual(distance(y,b,"RMS"),np.sqrt(14/3))
        self.assertAlmostEqual(distance(y,b,"MAE"),2.)
    def test_rank_and_pearson(self):
        b=np.array([[1.,2.,3.],[1.,2.,3.]])
        self.assertAlmostEqual(distance(np.array([3.,2.,1.]),b,"Spearman distance"),2)
        self.assertAlmostEqual(distance(np.array([3.,2.,1.]),b,"Pearson distance"),2)
    def test_common_offset(self):
        b=np.array([[1.,2.,4.],[2.,5.,8.]])
        v=np.array([3.,4.,5.])
        for k in METRICS:
            self.assertAlmostEqual(distance(v,b,k),distance(v+13,b+13,k))
    def test_mse_decomposition(self):
        b=np.array([[1.,2.],[1.,2.]])
        s=np.array([[1.,4.],[3.,2.]])
        a=decompose(s,b)
        self.assertEqual(a,{"mean_square":2.,"centroid_square":1.,"dispersion":1.})
    def test_wrong_hash(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/"bad.gz"
            p.write_bytes(b"unverified")
            with self.assertRaises(ValueError):load(p)

@unittest.skipUnless(os.environ.get("DNALAB_SKIN_ARRAY"),"set pinned matrix path")
class SourceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x,cls.groups=load(os.environ["DNALAB_SKIN_ARRAY"])
        cls.result=audit(cls.x,cls.groups)
    def test_source_dimensions(self):
        self.assertEqual(self.x.shape,(33,41345))
        self.assertEqual(self.result["common_baseline_upper_half"],18142)
        self.assertEqual(len(self.result["rows"]),20)
    def test_reproduce_published_aggregate(self):
        expected=json.loads((ROOT/"results.json").read_text())
        self.assertEqual(self.result,expected)
    def test_primary_and_sensitivity_directions(self):
        self.assertTrue(all(r["delta"]<0 and r["loo_max_delta"]<0 for r in self.result["rows"]))
        rows={(r["subset"],r["species"],r["metric"]):r for r in self.result["rows"]}
        # Direction reproduces; stronger-Acomys ordering does not hold uniformly.
        self.assertLess(rows["all","Aco","RMS"]["fractional_reduction"],rows["all","Mus","RMS"]["fractional_reduction"])
        self.assertGreater(rows["baseline-high","Aco","RMS"]["fractional_reduction"],rows["baseline-high","Mus","RMS"]["fractional_reduction"])
    def test_decomposition(self):
        for r in self.result["decomposition"]:
            for day in ["day7","day14"]:
                a=r[day]
                self.assertAlmostEqual(a["mean_square"],a["centroid_square"]+a["dispersion"])
            self.assertLess(r["change"]["centroid_square"],0)
            self.assertLess(r["change"]["dispersion"],0)

if __name__=="__main__": unittest.main()
