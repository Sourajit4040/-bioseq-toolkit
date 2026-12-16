import unittest
from bioseq import *

class SequenceTests(unittest.TestCase):
    def test_fasta(self):
        self.assertEqual(list(read_fasta(['>a desc','acg','T','>b','NN'])), [('a desc','ACGT'),('b','NN')])
    def test_bad_fasta(self):
        with self.assertRaises(ValueError): list(read_fasta(['ACG']))
    def test_gc(self):
        self.assertEqual(gc_content('GCATNN'),50)
        with self.assertRaises(ValueError): gc_content('NN')
    def test_reverse(self):
        self.assertEqual(reverse_complement('ATGCN'),'NGCAT')
    def test_transcribe(self):
        self.assertEqual(transcribe('ATGC'),'AUGC')
    def test_translate(self):
        self.assertEqual(translate('ATGGCTTAANNNG'),'MA*X')
        self.assertEqual(translate('AATG',1),'M')
    def test_orf_forward(self):
        self.assertIn(ORF(0,9,'+','MA'),find_orfs('ATGGCTTAA'))
    def test_orf_reverse(self):
        self.assertIn(ORF(0,9,'-','MA'),find_orfs('TTAAGCCAT'))
    def test_nested(self):
        self.assertEqual([o.protein for o in find_orfs('ATGATGTAA') if o.strand=='+'],['MM','M'])
    def test_ambiguous(self):
        self.assertFalse(find_orfs('ATGNNNTAA'))
    def test_invalid(self):
        with self.assertRaises(ValueError): normalize('AU')

if __name__ == '__main__': unittest.main()
