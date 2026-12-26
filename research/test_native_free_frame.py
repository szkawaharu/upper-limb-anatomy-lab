import unittest
import numpy as np
from native_free_frame import encode,decode,free_components
class TestNativeFreeFrame(unittest.TestCase):
    def setUp(self):
        self.c=np.array([1,0,2,0],dtype='u1')
        self.x=np.arange(60,dtype='<f4').reshape(5,12)
        self.x[1,3]=-0.0
    def test_free_exact_and_pins_omitted(self):
        p,m=encode(self.x,self.c)
        out=decode(p,m,self.c)
        self.assertTrue(np.array_equal(out.view('<u4'),self.x.view('<u4')[:,free_components(self.c)]))
        self.assertEqual(m['rawBytes'],5*6*4)
        y=self.x.copy();y[:,0:3]=10001
        q,n=encode(y,self.c)
        self.assertEqual(p,q);self.assertNotEqual(m['sourceFullRawSHA'],n['sourceFullRawSHA'])
    def test_wrong_classes_rejected(self):
        p,m=encode(self.x,self.c)
        with self.assertRaises(ValueError):decode(p,m,np.array([0,1,2,0],dtype='u1'))
    def test_corrupt_and_wrong_decoded_hash(self):
        p,m=encode(self.x,self.c)
        with self.assertRaises(ValueError):decode(bytes([p[0]^1])+p[1:],m,self.c)
        with self.assertRaises(ValueError):decode(p,dict(m,rawSHA='0'*64),self.c)
    def test_layout_rejected(self):
        with self.assertRaises(ValueError):encode(self.x.astype('f8'),self.c)
        with self.assertRaises(ValueError):encode(self.x[:,:3],self.c)
        p,m=encode(self.x,self.c)
        with self.assertRaises(ValueError):decode(p,dict(m,count=6),self.c)
if __name__=='__main__':unittest.main()
