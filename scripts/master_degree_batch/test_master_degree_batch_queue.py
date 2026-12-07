import unittest
from copy import deepcopy
import master_degree_batch_queue as q

class QueueTests(unittest.TestCase):
    def setUp(self):
        self.public={'id':'pmid-1','kind':'pubmed','source':'https://pubmed.ncbi.nlm.nih.gov/1/','pmid':'1'}
        self.reg={'tasks':[self.public]}
        self.man={'scope':'masters-non-is','schema_version':1,'tracks':[{'key':'ocular'}],'tasks':[
            {'id':'e','topic':'ocular','kind':'public_engine','dependencies':[],'engine_id':'pmid-1'},
            {'id':'design','topic':'ocular','kind':'scientific_work','dependencies':['e'],'requires_review':True},
            {'id':'analysis','topic':'ocular','kind':'scientific_work','dependencies':['design'],'requires_review':True}]}
        self.r={'id':'pmid-1','kind':'pubmed','source':self.public['source'],'task_sha256':q.sha(self.public),'status':'completed','evidence_tier':'bibliographic_metadata','checkpoints':{'CP01':{'status':'passed'}}}
    def test_missing(self):
        s=q.build(self.man,self.reg)
        self.assertEqual(s['queue_status_counts'],{'pending_engine':1,'waiting_gate':2})
    def test_verified_metadata_does_not_promote_science(self):
        s=q.build(self.man,self.reg,{'results':[self.r]})
        self.assertEqual(s['queue_status_counts'],{'metadata_verified':1,'review_ready':1,'waiting_gate':1})
        self.assertEqual(s['scientific_status'],'HOLD')
    def test_stale_hash(self):
        self.r['task_sha256']='old'
        s=q.build(self.man,self.reg,{'results':[self.r]})
        self.assertEqual(s['queue_status_counts']['hold'],1)
    def test_failed_evidence(self):
        self.r['status']='failed'
        s=q.build(self.man,self.reg,{'results':[self.r]})
        self.assertEqual(s['queue_status_counts']['hold'],1)
    def test_duplicate_result(self):
        s=q.build(self.man,self.reg,{'results':[self.r,self.r]})
        self.assertEqual(s['queue_status_counts']['hold'],1)
    def test_cycle(self):
        self.man['tasks'][1]['dependencies']=['analysis']
        with self.assertRaises(ValueError):q.build(self.man,self.reg)
    def test_missing_review(self):
        self.man['tasks'][1]['requires_review']=False
        with self.assertRaises(ValueError):q.build(self.man,self.reg)
    def test_wrong_scope(self):
        self.man['scope']='is'
        with self.assertRaises(ValueError):q.build(self.man,self.reg)
    def test_geo_requires_inventory(self):
        self.public.update(kind='geo',accession='GSE1')
        self.r.update(kind='geo',evidence_tier='public_metadata',task_sha256=q.sha(self.public))
        self.assertEqual(q.build(self.man,self.reg,{'results':[self.r]})['queue_status_counts']['hold'],1)

if __name__=='__main__':unittest.main()

