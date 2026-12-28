import unittest
from analyze import load
class EvidenceTests(unittest.TestCase):
    def test_biopsy_denominators(self):
        rows=load()["paired_histology"]
        self.assertEqual([(r["numerator"],r["denominator"]) for r in rows],[(13,15),(4,15),(10,11),(10,14),(2,14)])
    def test_trial_endpoints(self):
        t=load()["metastatic_pdac"]
        self.assertEqual(sum(a["randomized"] for a in t["arms"]),770)
        self.assertEqual([a["median"] for a in t["arms"]],[11.1,9.2])
        self.assertGreater(t["orr_p"],.05)
if __name__=="__main__":unittest.main()
