import unittest
from analyze import flows,bounds,margins,audit,exhaustive
class Tests(unittest.TestCase):
    def test_identical_single_label(self):
        self.assertEqual(bounds((8,0,0),(8,0,0)),(0,0))
        self.assertEqual(len(list(flows((8,0,0),(8,0,0)))),1)
    def test_disjoint(self):
        self.assertEqual(bounds((8,0,0),(0,8,0)),(8,8))
    def test_margins(self):
        for f in flows((2,1,1),(1,1,2)):self.assertEqual(margins(f),((2,1,1),(1,1,2)))
    def test_example(self):
        r=audit((12,6,2),(8,8,4))
        self.assertEqual((r["feasible_tables"],r["min_switches"],r["max_switches"]),(137,4,20))
    def test_exhaustive(self):
        self.assertEqual(exhaustive()["pairs_nonidentifiable"],1764)
if __name__=="__main__":unittest.main()
