import unittest
import numpy as np
import pandas as pd
from analyze import contrast_vector
class DesignTests(unittest.TestCase):
    def test_interaction(self):
        md=pd.DataFrame({"genotype":["WT"]*4+["mutant"]*4,"condition":["control"]*2+["treated"]*2+["control"]*2+["treated"]*2})
        g=md.genotype.eq("mutant").astype(int);c=md.condition.eq("treated").astype(int)
        matrix=pd.DataFrame({"intercept":1,"g":g,"c":c,"gc":g*c})
        self.assertEqual(contrast_vector(matrix,md).tolist(),[0,0,0,-1])
        self.assertEqual(contrast_vector(matrix[matrix.columns[::-1]],md).tolist(),[-1,0,0,0])
    def test_reject_inconsistent_cell(self):
        md=pd.DataFrame({"genotype":["WT"]*4+["mutant"]*4,"condition":["control"]*2+["treated"]*2+["control"]*2+["treated"]*2})
        matrix=pd.DataFrame({"intercept":1,"g":md.genotype.eq("mutant").astype(int)})
        matrix.iloc[0,0]=2
        with self.assertRaises(ValueError):contrast_vector(matrix,md)
    def test_reject_singleton(self):
        md=pd.DataFrame({"genotype":["WT","WT","mutant","mutant"],"condition":["control","treated","control","treated"]})
        matrix=pd.DataFrame({"intercept":1,"g":md.genotype.eq("mutant").astype(int)})
        with self.assertRaises(ValueError):contrast_vector(matrix,md)
if __name__=="__main__":unittest.main()
