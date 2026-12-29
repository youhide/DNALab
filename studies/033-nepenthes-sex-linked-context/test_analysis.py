import unittest
import pandas as pd
from analyze import summarize, analyze, load_tables, TAXA
import os
class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r=analyze(load_tables(os.environ["DNALAB_NEPENTHES_TABLE"]))
    def test_short_records(self):
        a=self.r["ddRAD_tags"]
        self.assertEqual((a["rows"],a["male_specific_union"],a["single_taxon"],a["shared_exactly_two"],a["sex_associated_only"]),(183,135,129,6,48))
    def test_no_short_pervillei_overlap(self):
        a=self.r["ddRAD_tags"]
        self.assertEqual(a["by_taxon"],{"gracilis":22,"pervillei":44,"rafflesiana_s.l.":75})
        self.assertEqual(a["pair_intersections"]["gracilis__pervillei"],0)
        self.assertEqual(a["pair_intersections"]["pervillei__rafflesiana_s.l."],0)
    def test_transcript_overlap(self):
        b=self.r["direct_transcripts"]
        self.assertEqual((b["rows"],b["shared_exactly_two"],b["shared_all_three"]),(7,6,0))
        self.assertEqual(b["pair_intersections"]["pervillei__rafflesiana_s.l."],2)
    def test_grouped_records(self):
        self.assertEqual(len(self.r["transcript_prefix_groups"]),3)
        self.assertEqual(self.r["shared_prefixes"],2)
        self.assertEqual(self.r["tag_to_transcript"],{"matched_tag_rows":41,"distinct_transcript_ids":38})
    def test_bad_input(self):
        df=pd.DataFrame({"id":[1,1],**{c:["","male-specific"] for c in TAXA}})
        with self.assertRaises(ValueError):summarize(df,"id")
if __name__=="__main__":unittest.main()
