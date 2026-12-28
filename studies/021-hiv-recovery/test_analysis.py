import unittest,numpy as np
from analyze import cascade,load
class RecoveryTests(unittest.TestCase):
    def test_denominator_cascade(self):
        x=load();v=cascade(x["who_2025"])
        np.testing.assert_allclose(v,[100,88,78.32,74.404])
        self.assertTrue(all(a>=b for a,b in zip(v,v[1:])))
    def test_followup(self):
        x=load();g=x["german_cohorts"];e=x["ethiopian_cohort"]
        self.assertEqual(g["participants"],8927);self.assertEqual(g["complete_10_year_followup"],740)
        self.assertEqual([r["cells_per_ul"] for r in g["cd4_median"]],[257,444,591,630])
        self.assertEqual(e["participants"],227)
        self.assertEqual(e["cd4_500_percent_during_followup"],69.6)
if __name__=="__main__":unittest.main()
