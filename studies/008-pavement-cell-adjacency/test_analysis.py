import unittest
import pandas as pd,numpy as np
from analyze import fetch,read_graph,interior,edges,label_edges,HERE
class TissueTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.m,cls.f=fetch(HERE/".cache",True)
    def test_14_graphs(self):
        g_count=0
        for n,s in self.m.items():
            if s["kind"]!="adjacency":continue
            a,g=read_graph(self.f[n]);g_count+=1
            self.assertTrue(interior(g,2)<=interior(g,1))
            self.assertTrue(all(0 not in g[k] for k in interior(g,1)))
        self.assertEqual(g_count,14)
    def test_two_label_qc(self):
        for frame,expected in [('T00',(472,1175,1177,1175)),('T11',(1845,4578,4586,4577))]:
            ids,pix,_=label_edges(self.f[f"2823_PA-{frame}.png"])
            _,g=read_graph(self.f[f"2823_PA-{frame}_neighbours.json"])
            self.assertEqual(ids,set(g));e=edges(g)
            self.assertEqual((len(ids)-1,len(pix),len(e),len(pix&e)),expected)
    def test_interior(self):
        a,g=read_graph(self.f["2823_PA-T11_neighbours.json"])
        self.assertEqual(len(interior(g,1)),554)
        self.assertEqual(len(interior(g,2)),51)
    def test_nonrepresentative_zero(self):
        a,g=read_graph(self.f["3148_PD-T00_neighbours.json"])
        self.assertFalse(interior(g,1))
if __name__=="__main__":unittest.main()
