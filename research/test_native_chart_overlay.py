import copy
import unittest
import numpy as np
from native_chart_overlay import encode, decode


class TestOverlay(unittest.TestCase):
    def test_roundtrip_pinned_sparse_mixed_blocks(self):
        rng = np.random.default_rng(6)
        p = rng.normal(size=(41,52,3)).astype('<f4')
        q = p.copy(); q[1:-1,9:20] += .001
        # Deliberate large ULP sign change, and signed zero.
        q[7,9,0] = -p[7,9,0]; q[10,10,0] = -0.0
        fixed = np.zeros(52,dtype=bool); fixed[:8] = True
        m,f = encode(p,q,fixed,block_size=8)
        self.assertEqual(m['active'],list(range(9,20)))
        self.assertEqual(set(b['width'] for b in m['blocks']), {2,4})
        self.assertEqual(decode(p,fixed,m,f).tobytes(),q.tobytes())
    def test_empty_overlay_and_single_pose(self):
        p=np.zeros((1,3,3),dtype='<f4');mask=np.ones(3,bool)
        m,f=encode(p,p,mask)
        self.assertEqual(m['active'],[])
        self.assertEqual(decode(p,mask,m,f).tobytes(),p.tobytes())
    def test_reject_pins_and_endpoints(self):
        p=np.ones((4,3,3),dtype='<f4');mask=np.array([True,False,False]);q=p.copy()
        q[1,0,1]=2
        with self.assertRaises(ValueError):encode(p,q,mask)
        q=p.copy();q[0,1,1]=2
        with self.assertRaises(ValueError):encode(p,q,mask)
    def test_corruption_and_layout(self):
        p=np.ones((9,3,3),dtype='<f4');q=p.copy();q[1:-1,1,1]+=np.float32(0.001)
        m,f=encode(p,q,np.zeros(3,bool),3);mask=np.zeros(3,bool)
        wrong=p.copy();wrong[2,0,0]=3
        with self.assertRaises(ValueError):decode(wrong,mask,m,f)
        bad=copy.deepcopy(m);bad['active']=[1,1]
        with self.assertRaises(ValueError):decode(p,mask,bad,f)
        bad=copy.deepcopy(m);bad['blocks'][0]['start']=1
        with self.assertRaises(ValueError):decode(p,mask,bad,f)
        key=next(iter(f));bad=dict(f);bad[key]=bad[key][:-1]+b'X'
        with self.assertRaises(ValueError):decode(p,mask,m,bad)
        bad=copy.deepcopy(m);bad['candidateSHA']='0'*64
        with self.assertRaises(ValueError):decode(p,mask,bad,f)
if __name__=='__main__':unittest.main()
