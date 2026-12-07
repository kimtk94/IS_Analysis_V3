import unittest,json,io,hashlib
from unittest.mock import patch
import batch003 as q
import batch002 as b
class Tests(unittest.TestCase):
    def test_registry(self):
        r=q.reg()
        self.assertEqual(len(r),30)
        self.assertEqual(len({t["topic"] for t in r}),7)
        self.assertEqual(len({q.digest(t) for t in r}),30)
        self.assertEqual(sum(t["kind"]=="literature" for t in r),14)
    def test_hash(self):
        t=q.reg()[0];self.assertNotEqual(q.digest(t),q.digest({**t,"purpose":"changed"}))
    def test_holm(self):
        self.assertEqual(b.holm([.01,.04,.03]),[.03,.06,.06])
    def test_target_header(self):
        with self.assertRaises(b.Hold):q.read_targets(iter([]),["ID_REF","GSM2"],["GSM1"],{"x":"G"})
    def test_missing_target(self):
        with self.assertRaises(b.Hold):q.read_targets(iter([["!series_matrix_table_end"]]),["ID_REF","GSM1"],["GSM1"],{"x":"G"})
    def test_valid_target(self):
        x,n=q.read_targets(iter([["x","2.3"],["!series_matrix_table_end"]]),["ID_REF","GSM1"],["GSM1"],{"x":"G"})
        self.assertEqual((x,n),({"x":[2.3]},1))
    def test_panel(self):
        p=json.loads((q.ROOT/"batch003_panel.json").read_text(encoding="utf-8-sig"))
        self.assertEqual(len(p),24);self.assertEqual(len({x["id"] for x in p}),24)
    def test_no_raw_case_export(self):
        r=q.reg()
        self.assertTrue(all(t["kind"]!="raw_fastq" for t in r))
    def test_correction(self):
        p={"id":"a","kind":"geo","source":"GSE1"}
        self.assertEqual(q.digest(p),hashlib.sha256(json.dumps(p,sort_keys=True,separators=(",",":")).encode()).hexdigest())
if __name__=="__main__":unittest.main()

