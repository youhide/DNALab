import os
import pathlib
import unittest
import numpy as np
from analyze import read,groups,statistics,run,STAGES,PUBLISHED_F,PUBLISHED_DF,PUBLISHED_TUKEY
P=pathlib.Path(os.environ.get("DNALAB_036_SOURCE","../source.xlsx"))

class Audit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows=read(P)
        cls.data=run(cls.rows)
    def test_archive_rows(self):
        self.assertEqual(len(self.rows),599)
    def test_literal_counts(self):
        self.assertEqual([self.data["literal"][k]["n"] for k in ("length","width","thickness")],[451,451,148])
    def test_no_proto_thickness_literal(self):
        self.assertEqual(self.data["literal"]["thickness"]["stage_summary"][STAGES[0]]["n"],0)
    def test_length_width_source_statistics(self):
        for k in ("length","width"):
            v=self.data["literal"][k]
            self.assertEqual(v["residual_df"],PUBLISHED_DF[k])
            self.assertEqual(round(v["f"],1),PUBLISHED_F[k])
    def test_literal_discrepancy(self):
        v=self.data["literal"]["thickness"]
        self.assertNotEqual(v["residual_df"],PUBLISHED_DF["thickness"])
        self.assertNotEqual(round(v["f"],2),PUBLISHED_F["thickness"])
    def test_posthoc_reconstruction(self):
        v=self.data["alternatives"]["reconstructed"]
        self.assertEqual(v["n"],136)
        self.assertEqual(v["residual_df"],129)
        self.assertEqual(round(v["f"],2),51.89)
    def test_adjacent_tukey(self):
        v=self.data["alternatives"]["reconstructed"]["adjacent_tukey"]
        self.assertEqual(len(v),6)
        for row,p in zip(v,PUBLISHED_TUKEY):
            if p is None:self.assertLess(row["p"],0.001)
            else:self.assertEqual(round(row["p"],3),p)
    def test_published_thickness_means(self):
        v=self.data["alternatives"]["reconstructed"]["stage_summary"]
        for s,mean,se in ((STAGES[1],11.05,.21),(STAGES[2],13.07,.32),(STAGES[3],14.86,.38),(STAGES[5],15.97,.84),(STAGES[6],23.87,.76)):
            self.assertEqual(round(v[s]["mean"],2),mean)
            self.assertEqual(round(v[s]["se"],2),se)
    def test_disputed_block_and_no_silent_change(self):
        literal=groups(self.rows,"thickness")
        v=groups(self.rows,"thickness","reconstructed")
        self.assertEqual(len(v[STAGES[0]]),21)
        self.assertEqual(len(literal[STAGES[1]])-len(v[STAGES[1]]),21)
        self.assertEqual(len(literal[STAGES[3]])-len(v[STAGES[3]]),12)
        self.assertEqual(sum(map(len,literal.values()))-sum(map(len,v.values())),12)
    def test_trajectory_reversal(self):
        a=self.data["literal"]["thickness"]["stage_summary"]
        b=self.data["alternatives"]["reconstructed"]["stage_summary"]
        self.assertLess(a[STAGES[3]]["mean"],a[STAGES[2]]["mean"])
        self.assertGreater(b[STAGES[3]]["mean"],b[STAGES[2]]["mean"])
    def test_row_pairs_descriptive_only(self):
        r=self.data["row_pairs"]
        self.assertEqual(sum(v["n"] for v in r.values()),451)
        self.assertEqual([r[s]["radial_longer_count"] for s in STAGES],[37,49,4,1,77,75,39])
        self.assertTrue(all(v["n"]>=v["radial_longer_count"]+v["equal_count"] for v in r.values()))
    def test_bad_input_refused(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            x=pathlib.Path(d)/"bad.xlsx"; x.write_bytes(b"not the original")
            with self.assertRaises(ValueError):read(x)

if __name__=="__main__":unittest.main()
