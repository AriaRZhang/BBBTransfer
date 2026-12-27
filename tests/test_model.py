import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from bbbtransfer import BBBTransfer
from bbbtransfer.ranks import singscore

class TestModel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.m=BBBTransfer.load_reference('1.0.1')
        cls.x=pd.read_csv(Path(__file__).parents[1]/'example/synthetic.csv',index_col=0)
    def apply(self,x=None):
        return self.m.analyse(self.x if x is None else x,ids='ensembl')
    def test_reference(self):
        self.assertEqual(self.m.reference.module.value_counts().to_dict(),{'P1':165,'P2':279})
        with self.assertRaises(ValueError):BBBTransfer.load_reference('unavailable')
    def test_scores(self):
        res=self.apply()
        np.testing.assert_allclose(res.scores.P1,res.scores.P1_ME+res.scores.P1_cortex,atol=1e-12)
        np.testing.assert_allclose(res.scores.P1,res.contributions.loc[res.mapping.query("module=='P1' and status=='scored'").index].sum(),atol=1e-12)
        np.testing.assert_allclose(res.scores.mean(),0,atol=1e-12)
    def test_reference_values(self):
        old=pd.read_csv(Path(__file__).parents[1]/'example/expected.csv',index_col=0)
        np.testing.assert_allclose(self.apply().scores.loc[old.index,old.columns],old,atol=1e-11)
    def test_symbols(self):
        r=self.m.reference
        x=self.x.reindex(r.ensembl.dropna()).dropna().rename(index=r.dropna().set_index('ensembl').gene.to_dict())
        np.testing.assert_allclose(self.m.score(x).P1,self.apply().scores.P1)
    def test_versions_and_order(self):
        v=self.x.iloc[::-1,::-1].rename(index=lambda a:a+'.11')
        np.testing.assert_allclose(self.apply(v).scores.iloc[::-1],self.apply().scores,atol=1e-12)
    def test_constant_and_missing(self):
        x=self.x.copy()
        i=self.apply().mapping.query("status=='scored' and module=='P1'").key.iloc[0]
        x.loc[i]=0
        np.testing.assert_allclose(self.apply(x).scores.P1,self.apply(x.drop(i)).scores.P1)
        with self.assertRaises(ValueError):self.m.analyse(x,'ensembl',1.0)
    def test_malformed(self):
        for x in [self.x.iloc[:,:1],pd.concat([self.x,self.x.iloc[:1]]),self.x*np.nan,
                  pd.concat([self.x,self.x.iloc[:1].rename(index=lambda a:a+'.3')]),self.x*0]:
            with self.assertRaises(ValueError):self.apply(x)
    def test_directed_bounds(self):
        x=pd.DataFrame({'a':[1,2,3,4],'b':[4,3,2,1]})
        y=singscore(x,{'down':[0,1],'up':[2,3]})
        np.testing.assert_allclose(y.up-y.down,[1,-1])
    def test_tie(self):
        x=pd.DataFrame({'a':[1,1,2,3]})
        self.assertAlmostEqual(singscore(x,{'g':[1]}).iloc[0,0],-.5)
        self.assertAlmostEqual(singscore(x,{'g':[1]},'average').iloc[0,0],-1/3)

if __name__=='__main__':
    unittest.main()
