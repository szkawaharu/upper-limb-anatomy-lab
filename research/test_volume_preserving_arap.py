import unittest
import numpy as np
from volume_preserving_arap import generate_target,oriented_closed,volume_and_gradient

class VolumeArapTest(unittest.TestCase):
    def setUp(self):
        self.x=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
        self.f=np.array([[0,2,1],[0,1,3],[0,3,2],[1,2,3]])
    def test_volume_gradient(self):
        v,g=volume_and_gradient(self.x,[self.f],[self.x.mean(0)])
        self.assertAlmostEqual(v[0],1/6)
        eps=1e-5
        for i in range(4):
            for j in range(3):
                a=self.x.copy();b=self.x.copy();a[i,j]+=eps;b[i,j]-=eps
                va,_=volume_and_gradient(a,[self.f],[self.x.mean(0)])
                vb,_=volume_and_gradient(b,[self.f],[self.x.mean(0)])
                self.assertAlmostEqual(g[0,i,j],float((va[0]-vb[0])/(2*eps)),places=8)
    def test_reject_open_surface(self):
        self.assertTrue(oriented_closed(self.f));self.assertFalse(oriented_closed(self.f[:-1]))
        with self.assertRaises(ValueError):
            generate_target(self.x,self.x,[self.f[:-1]],np.array([0,0,1,1],bool),self.x,np.ones(4))
    def test_fixed_and_volume(self):
        target=self.x.copy();target[2]+=[.2,-.05,.1];target[3]+=[.1,.1,.25]
        active=np.array([False,False,True,True])
        r=generate_target(self.x,self.x,[self.f],active,target,np.ones(4)*.5,iterations=40)
        self.assertTrue(np.array_equal(r.vertices[~active],self.x[~active]))
        self.assertLess(abs(r.volume_final[0]-r.volume_ref[0]),1.e-8)
        self.assertGreater(np.linalg.norm(r.vertices-self.x),1.e-5)
    def test_two_parts_one_fixed(self):
        x=np.vstack([self.x,self.x+[2.,0.,0.]])
        target=x.copy();target[2]+=[.12,.08,.05];active=np.array([0,0,1,1,0,0,0,0],bool)
        r=generate_target(x,x,[self.f,self.f+4],active,target,np.ones(8),seams=np.array([[1,4,.3]]),iterations=35)
        self.assertTrue(np.array_equal(r.vertices[~active],x[~active]))
        self.assertTrue(np.allclose(r.volume_ref,r.volume_final,atol=1.e-8,rtol=0))
if __name__=='__main__':unittest.main()
