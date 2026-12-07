import unittest
from batch002 import triples,holm,Hold
class Tests(unittest.TestCase):
    def fixture(self):
        title=[prefix+str(i) for prefix in ('A','BD','BE') for i in range(1,28)]
        p=[str(i) for _ in range(3) for i in range(1,28)]
        c=['Baseline']*27+['1set']*27+['4set']*27
        return title,['GSM'+str(i) for i in range(1,82)],p,c,[t+'_'+s for t,s in zip(title,c)]
    def test_triplets(self):
        self.assertEqual(len(triples(*self.fixture())),81)
    def test_wrong_donor(self):
        t,g,p,c,d=self.fixture();p[0]='99'
        with self.assertRaises(Hold):triples(t,g,p,c,d)
    def test_wrong_condition(self):
        t,g,p,c,d=self.fixture();c[27]='4set';d[27]=t[27]+'_4set'
        with self.assertRaises(Hold):triples(t,g,p,c,d)
    def test_holm(self):
        self.assertEqual(holm([.01,.04,.03]),[.03,.06,.06])
if __name__=='__main__':unittest.main()

