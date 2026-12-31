"""Transported local reciprocal source-witness separation proxy.
The actual limit remains original source reserve + .085mm; no
original owner changes. Artificial stages use continuous neutral
projection interpolation, not measured motion. Full reciprocal
and forward signed depth are independently required."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
H=lambda b:hashlib.sha256(b).hexdigest()
class Reciprocal:
 def __init__(self,g,lo,n,h):
  p=Path('../grid0700/joined-slide-reciprocal-guide0800.json');q=json.load(open(p));assert q['angle']==135 and q['sourceGroups']==[7,8] and q['mode']=='slide' and [x['bone']for x in q['rows']]==['scapula','humerus','T8','R7','R8','R9','R10','R11'];self.sha=H(p.read_bytes());self.rows=[]
  for r in q['rows']:
   w=r['rows']
   if not w:continue
   src=np.array([a['source']for a in w]);B=np.array([a['boneSource']for a in w]);normal=np.array([a['sourceNormal']for a in w]);reserve=np.array([a['sourceReserve']for a in w]);neutral=np.array([a['neutralProjectionMm']for a in w]);assert np.max(abs(np.einsum('ij,ij->i',src-B,normal)-neutral))<2e-8 and np.max(abs(np.linalg.norm(normal,axis=1)-1))<1e-10
   j,v=g.weights(src,lo,n,h);rig=g.rigs[135].get(r['bone']);rv=Rotation.from_quat(rig['q']).as_rotvec()if rig else np.zeros(3);a=np.array(rig['rest'])/g.S if rig else np.zeros(3);b=np.array(rig['p'])/g.S if rig else np.zeros(3)
   self.rows.append(dict(bone=r['bone'],j=j,w=v,B=B,normal=normal,limit=reserve+.085,neutral=np.maximum(neutral,reserve+.085),rv=rv,a=a,b=b))
 def evaluate(self,Y,t,grad=False):
  G=np.zeros_like(Y);severity=0.;count=0;rows={}
  for r in self.rows:
   P=np.einsum('ij,ijk->ik',r['w'],Y[r['j']]);rot=Rotation.from_rotvec(r['rv']*t);B=rot.apply(r['B']-r['a'])+r['a']+t*(r['b']-r['a']);n=rot.apply(r['normal']);limit=(1-t)*r['neutral']+t*r['limit'];v=np.einsum('ij,ij->i',P-B,n);e=np.maximum(v-limit,0);c=int((e>1e-5).sum());s=float(e@e);count+=c;severity+=s;rows[r['bone']]=dict(points=len(e),violations=c,maxExcessMm=float(e.max(initial=0)),severity=s)
   if grad:
    x=2*e[:,None]*n;z=r['w'][:,:,None]*x[:,None,:];G+=np.stack([np.bincount(r['j'].ravel(),weights=z[:,:,k].ravel(),minlength=len(Y))for k in range(3)],1)
  q=dict(violations=count,severity=severity,rows=rows)
  return (q,G)if grad else q
