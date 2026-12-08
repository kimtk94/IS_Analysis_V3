import unittest
import batch006 as b
class Tests(unittest.TestCase):
 def test_registry(self):
  r=b.reg();self.assertEqual(len(r),64);self.assertEqual(len({x['topic'] for x in r}),7)
  self.assertEqual(sum(x['kind']=='epmc' for x in r),30)
  self.assertEqual(sum(x['kind']=='hcc_modules' for x in r),4)
 def test_normalize(self):
  self.assertEqual(b.normalized("A B: C."),b.normalized("a-b c"))
  self.assertNotEqual(b.normalized("A B: C."),b.normalized("A different study"))
 def test_receipt_review(self):
  for topic in b.TOPICS:
   r=b.summary({'topic':topic});self.assertEqual(r['denominator'],len(r['results'])+len(r['unresolved']))
 def test_quantify(self):
  for topic in b.TOPICS:self.assertEqual(b.quantify({'topic':topic})['status'],'aggregate_comparison_complete')
 def test_article_identity(self):
  x=b'<article><front><article-meta><article-id pub-id-type="pmid">42</article-id><article-id pub-id-type="doi">10.1/test</article-id></article-meta></front></article>'
  self.assertEqual(b.prev.pmc_article(x,'42','10.1/test')[1]['pmid'],'42')
  with self.assertRaises(b.b.Hold):b.prev.pmc_article(x,'43','10.1/test')
 def test_held_science(self):
  self.assertTrue(all('scientific_status' not in x for x in b.reg()))
if __name__=='__main__':unittest.main()

