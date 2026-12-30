import unittest
from bbbtransfer.audit import midpoint
class MidpointTests(unittest.TestCase):
    def test_increasing(self):
        self.assertEqual(midpoint(2,0,3)['gap_direction'],'narrower')
        self.assertEqual(midpoint(1,0,3)['gap_direction'],'wider')
    def test_decreasing(self):
        self.assertEqual(midpoint(-2,0,-3)['gap_direction'],'narrower')
        self.assertEqual(midpoint(1,0,-3)['gap_direction'],'wider')
    def test_boundary(self):
        self.assertEqual(midpoint(-1,-3,1)['gap_direction'],'unchanged')
    def test_constant(self):
        self.assertIsNone(midpoint(1,2,2)['z_midpoint'])
    def test_invalid(self):
        with self.assertRaises(ValueError): midpoint(float('nan'),1,2)
