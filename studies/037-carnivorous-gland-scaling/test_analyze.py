import json
import os
import tempfile
import unittest
from fractions import Fraction as Q
from pathlib import Path

from analyze import (
    HERE, LABELS, analyze, constraints, feasible, intersect, midpoint,
    product, ratio, read_source, rounded, units, witness,
)

SOURCE = os.environ.get("DNALAB_037_SOURCE")


class Intervals(unittest.TestCase):
    def test_printed_precision(self):
        self.assertEqual(rounded("11.2"), (Q(223,20), Q(225,20)))
        self.assertEqual(rounded("1,940"), (Q(3879,2), Q(3881,2)))

    def test_positive_ratio(self):
        self.assertEqual(ratio((Q(4),Q(6)), (Q(2),Q(3))), (Q(4,3),Q(3)))
        with self.assertRaises(ValueError):
            ratio((Q(4),Q(6)), (Q(0),Q(3)))

    def test_closed_intersection(self):
        self.assertEqual(intersect((Q(1),Q(3)),(Q(3),Q(5))),(Q(3),Q(3)))
        self.assertFalse(feasible(intersect((Q(1),Q(2)),(Q(3),Q(4)))))

    def test_exact_joint_witness(self):
        u = [((Q(2),Q(2)),(Q(6),Q(6)),(Q(30),Q(30)))]
        self.assertEqual(witness((Q(3),Q(3)),(Q(5),Q(5)),(Q(15),Q(15)),u),(Q(3),Q(5)))

    def test_no_joint_product_witness(self):
        self.assertIsNone(witness((Q(2),Q(3)),(Q(5),Q(6)),(Q(20),Q(30)),[]))

    def test_invalid_source_bytes(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"bad.xml"; p.write_text("<article/>")
            with self.assertRaisesRegex(ValueError,"hash mismatch"):
                read_source(p)


@unittest.skipUnless(SOURCE, "Set DNALAB_037_SOURCE to the exact archived XML")
class ArchivedSource(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=read_source(Path(SOURCE))
        cls.result=analyze(cls.data)

    def test_columns_and_source_means(self):
        self.assertEqual(self.data["labels"],LABELS)
        self.assertEqual(self.data["anatomy"]["cells_per_gland"][:2],["46","174"])
        self.assertEqual(self.data["anatomy"]["glands_per_zone"][:2],["41","21"])
        self.assertEqual(self.data["scaling"]["volume mean"][:2],["11.2","119.6"])

    def test_mapping_counts(self):
        rows=self.result["four_mapping_sensitivities"]
        self.assertEqual([r["metric_matches_of_48"] for r in rows],[32,40,40,48])
        self.assertEqual([r["stages_of_12"] for r in rows],[8,10,10,12])
        self.assertEqual([r["joint_rows_of_6"] for r in rows],[4,4,4,6])

    def test_literal_controls_and_crossed_columns(self):
        a,b=self.result["four_mapping_sensitivities"][0],self.result["four_mapping_sensitivities"][-1]
        for r in a["rows"][:2]:
            self.assertEqual(r["metric_matches_by_stage"],[0,0])
            self.assertIsNone(r["joint_exact_witness"])
        for r in a["rows"][2:]:
            self.assertEqual(r["metric_matches_by_stage"],[4,4])
        for r in b["rows"]:
            self.assertEqual(r["metric_matches_by_stage"],[4,4])

    def test_witness_respects_all_three_printed_values(self):
        for i,r in enumerate(self.result["four_mapping_sensitivities"][-1]["rows"]):
            g,h=map(Q,r["joint_exact_witness"])
            for cell,gland,zone in units(self.data,i):
                mid=midpoint(intersect(gland,(cell[0]*g,cell[1]*g),(zone[0]/h,zone[1]/h)))
                self.assertTrue(cell[0]<=mid/g<=cell[1])
                self.assertTrue(zone[0]<=mid*h<=zone[1])

    def test_independent_anatomical_ratio_and_remaining_exception(self):
        self.assertTrue(all(x["matches_declared_cell_count"] for x in self.result["anatomical_area_ratio_check"]))
        b=self.result["four_mapping_sensitivities"][-1]
        self.assertEqual(b["joint_with_zone_rows"],5)
        self.assertIsNone(b["rows"][4]["joint_with_anatomical_zone_witness"])
        self.assertTrue(all(r["joint_with_anatomical_zone_witness"] for i,r in enumerate(b["rows"]) if i!=4))

    def test_checked_output(self):
        self.assertEqual(self.result,json.loads((HERE/"results.json").read_text()))


if __name__=="__main__":
    unittest.main()
