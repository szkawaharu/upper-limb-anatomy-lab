import unittest
import numpy as np
from silhouette_target import raster_parts,boundary_targets,pixel_affine
class Test(unittest.TestCase):
 def test_depth(self):
  f=np.array([[0,1,2]])
  a=np.array([[0,0,.1],[5,0,.1],[0,5,.1]])
  b=a.copy();b[:,2]=.2
  o,face,d=raster_parts([(b,f),(a,f)],(0,0,5,5))
  self.assertEqual(o[0,0],1);self.assertEqual(face[0,0],0)
  self.assertEqual(o[4,4],-1)
 def test_gap(self):
  f=np.array([[0,1,2],[0,2,3]])
  a=np.array([[0,0,0],[6,0,0],[6,4,0],[0,4,0]],float);b=a.copy();b[[1,2],0]=4
  s=raster_parts([(a,f)],(0,0,7,5));c=raster_parts([(b,f)],(0,0,7,5))
  t,r=boundary_targets(s,c,[(f,4)],max_distance=10)
  self.assertEqual(r[0]['missingPixels'],8);self.assertEqual(r[0]['supportedPixels'],8)
  self.assertGreater(t[0][0][:,0].max(),0);self.assertAlmostEqual(float(np.abs(t[0][0][:,1]).max()),0)
 def test_mask_and_affine(self):
  f=np.array([[0,1,2]]);a=np.array([[0,0,0],[5,0,0],[0,5,0]],float);s=raster_parts([(a,f)],(0,0,6,6));c=raster_parts([(a*.5,f)],(0,0,6,6))
  _,r=boundary_targets(s,c,[(f,3)],valid_pixels=np.zeros((6,6),bool));self.assertEqual(r[0]['missingPixels'],0)
  J=pixel_affine(np.eye(4).ravel(),np.eye(4).ravel(),100,50,.01)
  np.testing.assert_allclose(J,[[.5,0,0],[0,-.25,0]])
  q=np.eye(4);q[3,2]=1
  with self.assertRaises(ValueError):pixel_affine(q.ravel(order='F'),np.eye(4).ravel(),100,50,.01)
if __name__=='__main__':unittest.main()
