import unittest,math
from analyze import graph_metrics,randomize,edge_set,components,induced
class NullTests(unittest.TestCase):
    def test_known_motifs(self):
        tri={0:{1,2},1:{0,2},2:{0,1}}
        r=graph_metrics(tri)
        self.assertEqual(r["triangles"],1);self.assertEqual(r["wedges"],3);self.assertEqual(r["transitivity"],1)
        self.assertTrue(math.isnan(r["assortativity"]))
        line={0:{1},1:{0,2},2:{1}}
        r=graph_metrics(line);self.assertEqual(r["transitivity"],0);self.assertEqual(r["assortativity"],-1)
    def test_preservation_and_repeatability(self):
        n=16;g={i:{(i-1)%n,(i+1)%n,(i+8)%n} for i in range(n)}
        a,accept,overlap=randomize(g,100,8)
        b,_,_=randomize(g,100,8)
        self.assertEqual(a,b);self.assertEqual(len(edge_set(a)),len(edge_set(g)))
        self.assertEqual({u:len(v) for u,v in a.items()},{u:len(v) for u,v in g.items()})
        self.assertGreater(accept,0);self.assertLess(overlap,1);self.assertNotEqual(a,g)
    def test_component_choice(self):
        g={1:{2},2:{1},3:{4},4:{3,5},5:{4},6:set()}
        c=components(g);self.assertEqual(c,[{3,4,5},{1,2},{6}])
        self.assertEqual(induced(g,c[0]),{3:{4},4:{3,5},5:{4}})
    def test_reject_asymmetric(self):
        with self.assertRaises(ValueError):edge_set({1:{2},2:set()})
if __name__=="__main__":unittest.main()
