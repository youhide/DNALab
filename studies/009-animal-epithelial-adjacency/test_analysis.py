import unittest
import numpy as np
from analyze import infer,graph_from_contacts,retained,fetch,masks,HERE,cell_degrees
class MaskTests(unittest.TestCase):
    def test_two_regions(self):
        a=np.zeros((5,7),dtype=np.uint8);a[:,3]=255
        lab,filled,contacts,bad,outside,small=infer(a)
        self.assertEqual(int(lab.max()),2)
        self.assertEqual(contacts,{(1,2):5})
        self.assertEqual(outside,{1,2})
        self.assertFalse(small)
    def test_contact_and_border(self):
        c={(1,2):1,(2,3):5,(3,4):7,(4,5):7}
        g1=graph_from_contacts(c,5,1);g3=graph_from_contacts(c,5,3)
        self.assertEqual(retained(g1,{1},1),{3,4,5})
        self.assertEqual(retained(g1,{1},2),{4,5})
        np.testing.assert_array_equal(cell_degrees(g3,{3,4,5}),[2,2,1])
    def test_archive(self):
        p=fetch(HERE/".cache",True)
        self.assertEqual(sum(1 for _ in masks(p)),31)
    def test_first_real_image(self):
        stage,i,a,_=next(masks(fetch(HERE/".cache",True)))
        self.assertEqual((stage,i,a.shape),("dWL",1,(1026,1026)))
        lab,_,edges,bad,_,_=infer(a)
        n=int(lab.max());self.assertEqual(n,437)
        g1=graph_from_contacts(edges,n,1)
        k=retained(g1,bad,1)
        self.assertEqual(len(k),354)
        self.assertTrue(all(v in graph_from_contacts(edges,n,3)[u] for (u,v),length in edges.items() if length>=3))
if __name__=="__main__":unittest.main()
