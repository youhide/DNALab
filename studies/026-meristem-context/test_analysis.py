import io
import unittest
import numpy as np
from analyze import decode, audit, r, degrees
HEADER="Label,Value,Area (µm²),Center_X,Center_Y,Center_Z\n"
EDGE="label, neighbor, wall area\n"
def sample(edges,header=HEADER):
    geom=header+"".join(f"{n},1,1,{n},0,0\n" for n in range(1,5))
    return decode(io.StringIO(geom),io.StringIO(EDGE+edges))

class Tests(unittest.TestCase):
    def test_reciprocal(self):
        c,e=sample("1,2,2\n2,1,2\n2,3,1\n3,2,1\n")
        self.assertEqual(len(c),4)
        self.assertEqual(degrees(e,4).tolist(),[1,2,1,0])
    def test_zero_contacts(self):
        _,e=sample("1,2,0\n2,1,0\n")
        self.assertEqual(len(e),0)
    def test_invalid_edges(self):
        for rows in ("1,2,1\n","1,1,1\n","1,5,1\n5,1,1\n","1,2,1\n2,1,0\n","1,2,-1\n2,1,-1\n","1,2,1\n1,2,1\n2,1,1\n"):
            with self.subTest(rows=rows),self.assertRaises(ValueError):sample(rows)
    def test_alternate_header(self):
        c,_=sample("",HEADER.replace("µm²","micro m^2"))
        self.assertEqual(len(c),4)
    def test_same_edge(self):
        c=np.array([[0,0],[1,0],[2,0],[3,0],[4,0],[5,0]])
        e=np.array([[0,1],[1,2],[1,3],[2,3],[3,4],[4,5]])
        q=audit(c,e,0,.6)
        self.assertEqual(q["source_r"],q["halo_r"])
        self.assertTrue(np.isfinite(q["delta"]))
    def test_undefined(self):
        e=np.array([[0,1],[1,2],[0,2]])
        self.assertTrue(np.isnan(r(e,degrees(e,3))))
if __name__=="__main__":unittest.main()
