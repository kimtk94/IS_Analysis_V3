import unittest
import batch005 as b
class Tests(unittest.TestCase):
 def test_registry(self):
  r=b.registry();self.assertEqual(len(r),64);self.assertEqual(len({x['topic'] for x in r}),7)
  self.assertEqual(sum(x['kind']=='article' for x in r),30)
  self.assertEqual(sum(x['id'].startswith('repair-pmid-') for x in r),10)
 def test_identity(self):
  x=b'<article><front><article-meta><article-id pub-id-type="pmid">42</article-id><article-id pub-id-type="doi">10.1/test</article-id></article-meta></front></article>'
  self.assertEqual(b.pmc_article(x,'42','10.1/test')[1]['pmid'],'42')
  with self.assertRaises(b.b.Hold):b.pmc_article(x,'43','10.1/test')
  with self.assertRaises(b.b.Hold):b.pmc_article(x,'42','10.1/wrong')
 def test_nested_reference_not_identity(self):
  x=b'<article><front><article-meta><article-id pub-id-type="pmid">99</article-id></article-meta></front><body><article-id pub-id-type="pmid">42</article-id></body></article>'
  with self.assertRaises(b.b.Hold):b.pmc_article(x,'42')
 def test_prior_mismatches(self):
  out=[b.paper_audit({'topic':k}) for k in ('hcc','ocular','ckd','oral','muscle','metabolic')]
  self.assertEqual(sum(r['mismatches'] for r in out),10)
 def test_integration(self):
  for topic in b.TOPICS:self.assertEqual(b.integrate({'topic':topic})['status'],'aggregate_comparison_complete')
 def test_lipid_panel(self):
  self.assertEqual(len(b.LIPID),12);self.assertEqual(len(set(b.LIPID)),12)
if __name__=='__main__':unittest.main()

