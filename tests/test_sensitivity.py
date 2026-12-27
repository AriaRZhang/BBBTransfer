import unittest
import numpy as np
from bbbtransfer.sensitivity import crossing,sweep
class SensitivityTests(unittest.TestCase):
    def test_cross(self):
        np.testing.assert_allclose(crossing([1,-2,0,1,0],[-3,1,1,1,0]),
                                   [.75,1/3,np.nan,np.nan,np.nan],equal_nan=True)
    def test_sweep(self):
        d,g=sweep([[3,-1],[5,-3]],[[0,0],[2,2]],[0,.5,1])
        np.testing.assert_allclose(d,[-3,0,3])
        np.testing.assert_allclose(g, np.array([-3,0,3])*4/7/np.sqrt(2))
    def test_invalid(self):
        with self.assertRaises(ValueError):sweep([[0,1]]*2,[[0,1]]*2,[1.01])
        with self.assertRaises(ValueError):crossing(np.nan,1)
    def test_zero_variance(self):
        self.assertTrue(np.isnan(sweep([[0,1]]*2,[[1,2]]*2,[.5])[1][0]))
