import unittest
from analyze import load,relative_score_denominator
class PlateletTests(unittest.TestCase):
    def test_study_counts(self):
        t=load()["toyama_2023"];self.assertEqual((t["svr_baseline_n"],t["year_5_platelet_n"]),(110,64))
        self.assertEqual(t["platelet_means_thousands_per_ul"],[102,120,138])
    def test_arithmetic_not_clinical_calc(self):
        self.assertAlmostEqual(relative_score_denominator(1,1.25),.8)
        self.assertAlmostEqual(relative_score_denominator(1,1),1)
    def test_independent_statistics(self):
        a=load()["advanced_fibrosis_2020"]
        self.assertEqual(a["participants"],915);self.assertEqual(a["platelet_medians_thousands_per_ul"],[107,120])
if __name__=="__main__":unittest.main()
