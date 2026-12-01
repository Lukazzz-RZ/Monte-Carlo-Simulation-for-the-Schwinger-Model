import unittest
import tempfile
from pathlib import Path
import numpy as np
from analysis.analyze_series import COLUMNS, block_ratio, tau_int, read_series, analyse

class AnalysisTests(unittest.TestCase):
    def test_constant_sign(self):
        x=np.array([1.,2.,3.,4.])
        mean,se,n,k=block_ratio(x,np.ones(4),2)
        self.assertAlmostEqual(mean,2.5)
        self.assertAlmostEqual(se,1.)
        self.assertEqual((n,k),(4,2))

    def test_signed_ratio(self):
        s=np.array([1.,1.,1.,-1.,1.,1.])
        x=np.array([2.,3.,4.,5.,6.,7.])
        mean,se,n,k=block_ratio(x*s,s,2)
        self.assertAlmostEqual(mean,np.dot(x,s)/s.sum())
        replicas=np.array([ (x*s).sum()-(x*s)[i:i+2].sum() for i in (0,2,4) ])
        replicas/=np.array([s.sum()-s[i:i+2].sum() for i in (0,2,4)])
        self.assertAlmostEqual(se,np.sqrt(2/3*np.sum((replicas-replicas.mean())**2)))

    def test_zero_sign(self):
        self.assertEqual(block_ratio(np.ones(4),np.array([1,-1,1,-1]),2)[:2],(None,None))

    def test_unstable_leave_one_out(self):
        mean,se,*_=block_ratio(np.ones(4),np.array([1,1,1,-1]),2)
        self.assertIsNotNone(mean)
        self.assertIsNone(se)

    def test_constant_tau(self):
        self.assertIsNone(tau_int(np.ones(100)))

    def test_independent_and_correlated(self):
        rng=np.random.default_rng(42)
        white=rng.normal(size=20000)
        ar=white.copy()
        for i in range(1,len(ar)):
            ar[i]+=0.85*ar[i-1]
        self.assertLess(tau_int(white),2)
        self.assertGreater(tau_int(ar),3)

    def test_file_roundtrip(self):
        rng=np.random.default_rng(3)
        obs=rng.normal(size=(64,10))
        s=np.ones(64)
        data=np.column_stack((np.arange(1,65),obs,s,obs*s[:,None]))
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"series.dat"
            np.savetxt(p,data,header="beta = 10\ncolumns: "+" ".join(COLUMNS))
            meta,loaded=read_series(p)
            result=analyse(meta,loaded,8)
            self.assertEqual(result["blocks"],8)
            self.assertAlmostEqual(result["observables"]["q"]["mean"],obs[:,2].mean())
            data[0,12]+=1
            np.savetxt(p,data,header="columns: "+" ".join(COLUMNS))
            with self.assertRaises(ValueError):
                read_series(p)

if __name__=="__main__":
    unittest.main()
