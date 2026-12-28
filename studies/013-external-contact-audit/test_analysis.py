import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from analyze import HERE, fetch, convert, graph, centers, module
class ExternalAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=fetch(HERE/".cache",False)
    def test_input_and_empty_raw_adjacency(self):
        self.assertEqual(set(self.data),{"W-R1","W-R2"})
        for a in self.data.values():
            self.assertEqual(a.shape,(15,460,460))
            self.assertEqual(a.dtype,np.uint16)
            for f in (0,7,14):
                ids,direct,c,filled,bad,tiny,fragmented=convert(a[f])
                self.assertEqual(len(direct),0)
                self.assertEqual(set(np.unique(filled)),ids)
                self.assertGreater(len(c),900)
    def test_primary_graph(self):
        d=module("context","011-degree-context-audit")
        n=module("null","010-degree-preserving-baseline")
        a=module("animal","009-animal-epithelial-adjacency")
        for region,nodes,edges in [("W-R1",240,635),("W-R2",230,611)]:
            ids,_,c,_,bad,_,_=convert(self.data[region][0]);g=graph(ids,c,2)
            for u,neighbors in g.items():
                self.assertNotIn(u,neighbors)
                for v in neighbors:self.assertIn(u,g[v])
            keep=n.components(n.induced(g,a.retained(graph(ids,c,1),bad,1)))[0]
            q=d.compare(g,keep)
            self.assertEqual(q[:2],(nodes,edges))
            self.assertLess(q[2],0);self.assertGreater(q[3],0)
    def test_exact_halo_and_guard(self):
        p=module("planar","012-planar-crop-control")
        a=module("animal","009-animal-epithelial-adjacency")
        for movie in self.data.values():
            lab=movie[0];ids,_,c,_,bad,_,_=convert(lab);g=graph(ids,c,2)
            interior=a.retained(graph(ids,c,1),bad,1);xy=centers(lab,ids)
            roi={i for i in interior if all(115<=q<345 for q in xy[i])}
            halo=roi|{v for u in roi for v in g[u]};guard=p.guarded_nodes(g,roi)
            self.assertAlmostEqual(p.edge_corr(g,roi),p.edge_corr(g,roi,halo),places=12)
            self.assertAlmostEqual(p.edge_corr(g,guard),p.edge_corr(g,guard,roi),places=12)
            self.assertLess(len(guard),len(roi))
    def test_saved_sensitivity(self):
        x=pd.read_csv(HERE/"results/audit.csv")
        self.assertEqual(len(x),36);self.assertTrue((x.original_r<0).all());self.assertTrue((x.induced_r>0).all())
        np.testing.assert_allclose(x.halo_r,x.original_r,atol=1e-10)
        np.testing.assert_allclose(x.guard_r,x.guard_reference_r,atol=1e-10)
if __name__=="__main__":unittest.main()
