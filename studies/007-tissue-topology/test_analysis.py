import unittest
from pathlib import Path
import numpy as np
from analyze import parse,source,summarize,HERE
from simulate import graph_pair,walk
class TopologyTests(unittest.TestCase):
    def test_source_and_raw_counts(self):
        counts=parse(source(HERE/".cache",True))
        self.assertEqual(counts.sum(axis=1).sum(),5217)
        self.assertEqual(counts.loc["Xenopus",10],2)
        self.assertEqual(counts.loc["Drosophila",6],993)
        self.assertEqual(counts.loc["Cucumber",6],474)
    def test_corrupted_source_structure(self):
        data=source(HERE/".cache",True).replace(b"2.95%",b"3.95%",1)
        with self.assertRaises(ValueError):parse(data)
    def test_variation(self):
        c=parse(source(HERE/".cache",True));m,p,tv=summarize(c)
        np.testing.assert_allclose(p.sum(axis=1),1)
        np.testing.assert_allclose(tv,tv.T)
        np.testing.assert_allclose(np.diag(tv),0)
        self.assertAlmostEqual(tv.loc["Xenopus","Cucumber"],.087152,places=5)
    def test_graphs(self):
        a,b=graph_pair()
        for m in (a,b):
            np.testing.assert_array_equal(m,m.T)
            np.testing.assert_array_equal(m.sum(axis=1),3)
            self.assertEqual(np.linalg.matrix_rank(np.diag(m.sum(axis=1))-m),15)
            p=walk(m)
            np.testing.assert_allclose(p.sum(axis=1),1)
            self.assertTrue((p>=0).all())
        self.assertEqual(a[:8,8:].sum(),10);self.assertEqual(b[:8,8:].sum(),2)
        self.assertAlmostEqual(walk(a)[1,8:].sum(),10/48)
        self.assertAlmostEqual(walk(b)[1,8:].sum(),2/48)
if __name__=="__main__":unittest.main()
