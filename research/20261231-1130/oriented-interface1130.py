"""Source-near separation direction diagnostic.
Local transported vector is average of both chart maps' near-source chord;
actual pair should preserve positive projected source-facing gap as a soft
objective. This does not establish actual contact clearance, exact tangent,
or physiological attachment. Axis is frozen for each gradient proposal;
line search recomputes the whole objective.
"""
from pathlib import Path
import importlib.util,numpy as np
def load(name,file):
 s=importlib.util.spec_from_file_location(name,file);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
Near=load('near',Path(__file__).with_name('near-source-coupling1130.py')).Coupling
class Oriented(Near):
 def direction(self,Y,grad=False):
    a=np.zeros((len(self.groups),2,3));b=a.copy()
    for c,(r,s,j,w,k,v) in self.maps.items():
        a[r,s]=np.einsum('ij,ijk->ik',w,Y[c][j]);b[r,s]=np.einsum('ij,ijk->ik',v,Y[c][k])
    D=.5*(b[:,0]-a[:,0]+b[:,1]-a[:,1]);L=np.linalg.norm(D,axis=1);axis=D/np.maximum(L[:,None],1e-12)
    eligible=L>1e-7;e=b[:,1]-a[:,0];signed=np.einsum('ij,ij->i',e,axis)
    gap=np.linalg.norm(self.X2-self.X1,axis=1);target=.5*gap
    d=np.maximum(target-signed,0);d[~eligible]=0;loss=float(self.weights@(d*d))
    report={'samples':len(gap),'transportedAxisUsable':int(eligible.sum()),'reversedFacingPairs':int(((signed<0)&eligible).sum()),'softGapDeficits':int(((d>.02)&eligible).sum()),'weightedLoss':loss,'medianSignedGapMm':float(np.median(signed[eligible])),'worstSignedGapMm':float(signed[eligible].min()),'scope':__doc__}
    gg={}
    if grad:
     for c,(r,s,j,w,k,v) in self.maps.items():
      z=2*self.weights[r,None]*d[r,None]*axis[r]
      m0=s==0;m1=~m0
      gg[c]=self.m.charts[c].scatter(j[m0],w[m0],z[m0])+self.m.charts[c].scatter(k[m1],v[m1],-z[m1])
    return report,gg
