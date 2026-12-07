import unittest, json, csv, io
from pathlib import Path
import batch004 as b
class TestBatch004(unittest.TestCase):
    def test_registry(self):
        r=b.registry();self.assertEqual(len(r),64);self.assertEqual(len({x["id"] for x in r}),64)
        self.assertEqual(sum("retry_of" in x for x in r),20)
        self.assertEqual(sum("retry_of" not in x for x in r),44)
        self.assertEqual(len({x["topic"] for x in r}),7)
    def test_retry_identity(self):
        j=json.loads((b.ROOT/"batch004_prior.json").read_text(encoding="utf8"))["batch003"]
        failed={x["task"]:x for x in j["results"] if x["status"]=="failed"}
        for x in b.registry():
            if "retry_of" in x:
                self.assertEqual(x["prior_task_sha256"],failed[x["retry_of"]]["task_sha256"])
    def test_tsv(self):
        self.assertEqual(next(csv.reader(["x\ty"],delimiter="\t")),["x","y"])
    def test_publication_id(self):
        raw=b'<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>42</PMID><Article><ArticleTitle>Test</ArticleTitle><Abstract><AbstractText>Paired donor cohort GSE123.</AbstractText></Abstract></Article></MedlineCitation><PubmedData><ArticleIdList><ArticleId IdType="pubmed">42</ArticleId></ArticleIdList></PubmedData></PubmedArticle></PubmedArticleSet>'
        r=b.pubmed_rows(raw,{"42"})
        self.assertEqual(r[0]["geo_accessions"],["GSE123"])
        with self.assertRaises(b.b.Hold):b.pubmed_rows(raw,{"43"})
    def test_synthesis(self):
        for topic in ("hcc","ocular","oral","muscle"):
            r=b.synthesis({"topic":topic});self.assertEqual(r["status"],"aggregate_comparison_complete")
if __name__=="__main__":unittest.main()

