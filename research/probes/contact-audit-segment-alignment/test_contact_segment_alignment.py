from hashlib import sha256
import unittest
import numpy as np
from contact_segment_alignment import aligned_segment

class AlignmentTest(unittest.TestCase):
    def setUp(self):
        self.x=np.arange(6*2*3,dtype=np.float64).reshape(6,2,3)
        self.a=np.arange(61,67,dtype=float)
    def test_nonzero_offset_does_not_replay_first_shape_pair(self):
        data=list(aligned_segment(self.x,self.a,[{'lo':63.,'hi':64.},{'lo':64.,'hi':65.}],2,4))
        for j,(row,pair,r) in enumerate(data,start=2):
            self.assertEqual(r['sourceNodePair'],[j,j+1])
            self.assertEqual(r['sourceNodePairSha256'],sha256(self.x[j:j+2].astype('<f8').tobytes()).hexdigest())
            self.assertTrue(np.array_equal(pair,self.x[j:j+2]))
            self.assertFalse(np.array_equal(pair,self.x[j-2:j]))
            self.assertFalse(pair.flags.writeable)
    def test_start_at_zero_still_matches_first_pair(self):
        [(_,p,r)]=list(aligned_segment(self.x,self.a,[{'lo':61.,'hi':62.}],0,1))
        self.assertEqual(r['sourceNodePair'],[0,1])
        self.assertTrue(np.array_equal(p,self.x[:2]))
    def test_reject_rig_rows_from_a_different_slice(self):
        with self.assertRaisesRegex(ValueError,'angle mismatch'):
            list(aligned_segment(self.x,self.a,[{'lo':61.,'hi':62.}],2,3))
    def test_reject_bounds_or_length_mismatch(self):
        for trial in [self.x[:-1], self.x]:
            with self.assertRaises(ValueError):
                list(aligned_segment(trial,self.a,[{'lo':66.,'hi':67.}],5,6))

if __name__=='__main__': unittest.main()
