import unittest,json
from pathlib import Path
import numpy as np
from analyze import summarize,sign,HERE
class EvidenceTests(unittest.TestCase):
    def test_sign(self):
        self.assertEqual([sign(x) for x in [1,-1,0,np.nan]],["positive","negative","zero","not available"])
    def test_mappings(self):
        x=json.loads((HERE/"orthology-snapshot.json").read_text())
        self.assertEqual(len(x),6)
        for k,r in x.items():
            self.assertEqual({m["tax_id"] for m in r["mapping"]},{"9606","10090"})
            self.assertIn(k,[m["gene_id"] for m in r["mapping"] if m["tax_id"]=="9606"])
            self.assertEqual(len(r["sha256"]),64)
    def test_direction_and_scope(self):
        r=summarize(HERE.parent)
        self.assertEqual(len(r),30)
        human=r[r.dataset.str.startswith("human")]
        self.assertTrue((human.evidence=="descriptive only").all())
        self.assertTrue((human[human.marker=="CDKN1A"].direction_WT_minus_mutant=="positive").all())
        plant=r[r.dataset=="plant 90m"]
        self.assertEqual(set(plant[plant.direction_WT_minus_mutant!="not available"].marker),{"BRCA1","RAD51"})
if __name__=="__main__":unittest.main()
