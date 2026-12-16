import unittest
from bioseq.alignment import align
from bioseq.protein import analyze_protein
from bioseq.phylogeny import upgma

class ExpansionTests(unittest.TestCase):
    def test_global(self):
        r=align("ACG","AG")
        self.assertEqual((r.first,r.second,r.score),("ACG","A-G",2))
    def test_local(self):
        r=align("TTACGT","GGACGA",local=True)
        self.assertEqual((r.first,r.second,r.score,r.first_start,r.second_start),("ACG","ACG",6,2,2))
    def test_empty(self):
        self.assertEqual(align("","AA").score,-4)
    def test_no_local_match(self):
        self.assertEqual(align("A","T",local=True).score,0)
    def test_mass(self):
        self.assertAlmostEqual(analyze_protein("GG")["average_mass_da"],132.125,places=3)
    def test_composition(self):
        self.assertEqual(analyze_protein("aAC")["composition"],{"A":2,"C":1})
    def test_bad_protein(self):
        with self.assertRaises(ValueError): analyze_protein("AX")
    def test_tree(self):
        self.assertEqual(upgma({"a":"AAAA","b":"AAAT","c":"TTTT"}),"((a:0.125000,b:0.125000):0.312500,c:0.437500);")
    def test_bad_tree(self):
        with self.assertRaises(ValueError): upgma({"a":"AA","b":"A"})
