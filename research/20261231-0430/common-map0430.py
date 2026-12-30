"""Restore and evaluate the *same* five-muscle common ambient source map
from 04:00 research, with both stored local curl stages. Existing byte
coordinates reproduced independently; no new anatomical attachments."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('work0400');O=D/'results'
src=(D/'refine-shared0400.py').read_text();exec(compile(src[:src.index('v0=base(X,24)')],'04:00 shared flow','exec'))
R=Path('/tmp/stock-trap0330/reference');keys5=keys+['v59TrapLower'];local2rec=json.load(open(O/'shared-fit-0.5-local0.8-local2.5-30.json'))
def compact(Z,rec,steps=8,reverse=False,roundEach=False):
 Y=Z.copy();cen=np.array(rec['centerMm']);rad2=np.array(rec['supportRadiiMm']);co2=[np.array(q['coefficients']).reshape(-1,3)for q in rec['history']]
 for coeff in (co2[::-1]if reverse else co2):
  def vel(V,_):
   out=np.zeros_like(V)
   for c,r,a in zip(cen,rad2,coeff):
    if N(a)<1e-14:continue
    q=V-c;z=N(q);i=.15*r;u=np.clip((z-i)/(r-i),0,1);ww=1-u*u*u*(10-15*u+6*u*u);dw=-30*u*u*(1-u)*(1-u)/(r-i);g=np.divide(q,z[:,None],out=np.zeros_like(q),where=z[:,None]>0)*dw[:,None];out+=ww[:,None]*a+.5*(np.sum(g*q,1)[:,None]*a-q*(g@a)[:,None])
   return out
  Y=rk(Y,steps,lambda t:None,vel,reverse)
  if roundEach:Y=(Y*S).astype('<f4').astype(float)/S
 return Y
def realmap(world):
 # Input original exact dyadic world coordinates. Same mm conversion and
 # same Float32 checkpoint rounding as actual source pose.
 Z=np.asarray(world,float)/S
 Y=local((base(Z,24)*S).astype('<f4').astype(float)/S,8,roundEach=True)
 Y=compact(Y,local2rec,8,roundEach=True)
 return (Y*S).astype('<f4')
def cmap(world,n=24):
 Z=np.asarray(world,float)/S
 return compact(local(base(Z,n),n),local2rec,n)*S
if __name__=='__main__':
 for k in keys5:
  p=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3);a=np.fromfile(O/f'{k}-shared-fit-0.5-local0.8-local2.5-30.f32','<f4').reshape(-1,3);b=realmap(p)
  print(k,len(p),'replay vertex mismatch',int(np.any(a!=b,1).sum()),'maxMm',float(N(a.astype(float)-b.astype(float)).max()/S),flush=True);assert np.array_equal(a,b)
