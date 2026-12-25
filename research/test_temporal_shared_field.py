import unittest
import numpy as np
from temporal_shared_field import raised_cosine_weights,shared_series,normalized_volume_gradient,volume_interval_rows

class Test(unittest.TestCase):
 def test_endpoints_pins(self):
  p=np.arange(27,dtype=float).reshape(3,3,3)/3;d=np.array([[0,0,0],[.4,0,0],[0,0,0]]);w=raised_cosine_weights([-1,0,1],0,1)
  q=shared_series(p,d,w,[False,True,False],.01)
  np.testing.assert_array_equal(q[[0,2]],p[[0,2]])
  np.testing.assert_array_equal(q[:,[0,2]],p[:,[0,2]])
  self.assertAlmostEqual(q[1,1,0],p[1,1,0]+.4,places=5)
 def test_volume_gradient(self):
  x=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1]],float);f=np.array([[0,2,1],[0,1,3],[0,3,2],[1,2,3]])
  v,g=normalized_volume_gradient(x,f,1/6,np.zeros(3));self.assertAlmostEqual(v,1)
  y=x.copy();y[1,0]+=1e-6;q,_=normalized_volume_gradient(y,f,1/6,np.zeros(3));self.assertAlmostEqual((q-v)/1e-6,g[1,0],places=7)
  A,b=volume_interval_rows(v,g,.5,.95,1.05);np.testing.assert_allclose(b,[.05,.05]);np.testing.assert_allclose(A[0],.5*g.ravel());np.testing.assert_allclose(A[1],-A[0])
 def test_reject_immovable(self):
  with self.assertRaises(ValueError):shared_series(np.zeros((3,2,3)),np.ones((2,3)),[0,1,0],[False,True])
if __name__=='__main__':unittest.main()
