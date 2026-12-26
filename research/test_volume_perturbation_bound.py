import unittest
import numpy as np
from volume_perturbation_bound import coefficients,bound,signed_volume

class TestBound(unittest.TestCase):
    def test_random_perturbations_at_many_times(self):
        rng=np.random.default_rng(5)
        a=rng.normal(size=(17,3));b=a+rng.normal(size=a.shape)*.2
        f=np.array([[0,k,k+1]for k in range(1,16)],dtype=int)
        g,m=coefficients(a,b,f);e=rng.uniform(0,.005,len(a));u=bound(e,f,g,m)
        for t in np.linspace(0,1,41):
            p=(1-t)*a+t*b
            for _ in range(10):
                d=rng.normal(size=p.shape);d/=np.maximum(np.linalg.norm(d,axis=1)[:,None],1e-30);d*=e[:,None]
                self.assertLessEqual(abs(signed_volume(p+d,f)-signed_volume(p,f)),u+1e-12)
    def test_cancellation_and_zero_radii(self):
        a=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1]],float)+100
        f=np.array([[0,2,1],[0,1,3],[0,3,2],[1,2,3]],int)
        g,m=coefficients(a,a,f);e=np.full(4,1e-5)
        old=sum(np.prod(np.linalg.norm(a[t],axis=1)+e[t])-np.prod(np.linalg.norm(a[t],axis=1)) for t in f)/6
        self.assertLess(bound(e,f,g,m),old/100)
        self.assertEqual(bound(np.zeros(4),f,g,m),0)
        with self.assertRaises(ValueError):bound(-e,f,g,m)
if __name__=='__main__':unittest.main()
