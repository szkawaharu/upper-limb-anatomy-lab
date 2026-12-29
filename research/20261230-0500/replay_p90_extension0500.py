"""Exact original p90 recovery through 70°, using pinned source and compact deltas only."""
from replay_p90_base0500 import *
from scipy.spatial.transform import Rotation
import gc
s=.00555
R={(x['plane'],round(x['elev']*32)):x['bones'] for x in J(P('rig090_0500.json'))['rows']}
# Original p57 chart is sampled at nonuniform exact knots. Only those are replayed.
allA=a['anglesDeg']; allQ=a['nodesWorldFloat32']
tail=J(P('recovery1100/work/1100-qualified-shoulder-chain.json'))['rows']
for x in tail:
 p=P(x['file']);assert H(p)==x['SHA'];v=np.load(p);assert np.array_equal(v['nodesWorldFloat32'][0],allQ[-1]);allA=np.r_[allA,v['anglesDeg'][1:]]; allQ=np.concatenate([allQ,v['nodesWorldFloat32'][1:]])
def initial(lo,hi,prev,p,expected):
 prev=np.load(prev);assert all(np.array_equal(prev[k],y)for k,y in [('rest',X),('sourceFaces',F),('classes',C)])
 A=allA[(allA>=lo)&(allA<=hi)];assert A[0]==lo and A[-1]==hi
 def raw(e):
  i=np.searchsorted(allA,e);assert allA[i]==e;q=allQ[i].astype(float)/s;st=round(e*32);aa=R[57,st]['clavicle'];bb=R[90,st]['clavicle'];d=Rotation.from_quat(bb['q']).apply(Rotation.from_quat(aa['q']).inv().apply(q-np.array(aa['p'])/s))+np.array(bb['p'])/s-q
  v=q+w[:,None]*d;v[C==1]=X[C==1];v[C==2]=Rotation.from_quat(bb['q']).apply(X[C==2]-np.array(bb['rest'])/s)+np.array(bb['p'])/s
  vf=(v*s).astype('<f4');vf[1896]=(vf[1896].astype(float)+(1-w[1896])*d[1896]*s).astype('<f4');return vf
 last=prev['nodesWorldFloat32'][-1];d0=last.astype(float)-raw(lo).astype(float);ids=np.flatnonzero(np.linalg.norm(d0,axis=1)>0);assert not C[ids].any()
 def corrected(e):
  vf=raw(e);vf[ids]=(vf[ids].astype(float)+d0[ids]).astype('<f4');return vf
 Q=np.stack([corrected(e)for e in A]);assert np.array_equal(Q[0],last);save(p,A,Q,expected);return p
def affine(p,manifest,weight,out):
 p=P(p);r=J(P(manifest));assert H(p)==r['initialSHA'];assert H(P(weight))==r['weightsSHA'];z=np.load(weight);ww=z['weights'];ctr=z['center'];assert str(z['sourceSHA'])==H(p)and str(z['candidateSHA'])==r['candidateSHA'];v=np.load(p);A=v['anglesDeg'];assert np.array_equal(A,r['angles'])and not ww[C!=0].any();Q=v['nodesWorldFloat32'];ids=np.flatnonzero(ww>0)
 for k,amps in enumerate(r['amplitudes']):
  if not amps:continue
  q=Q[k].astype(float)/s
  for amp in amps:
   d=-(q-ctr)*ww[:,None];q[ids]+=amp*d[ids]
  Q[k,ids]=(q[ids]*s).astype('<f4')
 save(out,A,Q,r['candidateSHA']);return out
def delta(p,d,out):
 p=P(p);z=np.load(d);assert str(z['sourceSHA'])==H(p);v=np.load(p);Q=v['nodesWorldFloat32'];A=v['anglesDeg']
 if 'xor' in z:
  ids=z['ids'];assert not C[ids].any();x=np.ascontiguousarray(z['xor'].T).view('<u4').reshape(len(Q),len(ids),3);Q.view('<u4')[:,ids]^=x
 else:
  ids=z['vertices'];assert not C[ids].any();Q[:,ids]=z['coordsWorldFloat32']
 save(out,A,Q,str(z['candidateSHA']));return out
def run():
 import sys
 if '--resume45' in sys.argv:
  prev=P('recovery1500/work/1500-p90-trap-0-45-final-joined.npz');assert H(prev)=='01c80fd9091e64e9d68a9bc24aac3292f1537bd95a7fb50863665d10c650f7fb'
 else:
  o=P('recovery1430/work');prev=P('recovery1400/work/1400-p90-trap-0-25-joined.npz');i=initial(25,35,prev,o/'1430-p90-trap-25-35-initial.npz',J(o/'1430-p90-affine049-replay.json')['initialSHA']);f=affine(i,o/'1430-p90-affine049-replay.json',o/'1430-p90-affine049-replay-weights.npz',o/'1430-p90-trap-25-35-affine049-corrected.npz');dst=o/'1430-p90-trap-0-35-joined.npz';join(prev,f,dst,o/'1430-p90-trap-0-35-own-proof.json');prev=dst
 for t,lo,hi,o,changes,joinname in [('1500',35,45,P('recovery1500/work'),['local-shape','midface'],'1500-p90-trap-0-45-final-joined.npz'),('1600',45,50,P('recovery1226-1600/work'),['local-shape'],'1600-p90-trap-0-50-final-joined.npz'),('1630',50,60,P('recovery1226-1630/work'),['seed-shape','residual-shape'],'1730-p90-trap-0-60-joined.npz'),('1730',60,70,P('recovery1226-1730/work'),['seed-shape'],'1730-p90-trap-0-70-joined.npz')]:
  if '--resume45' in sys.argv and t=='1500':continue
  h=f'{t}-p90-trap-{lo}-{hi}';m=o/f'{t}-p90-affine-raw-replay.json';i=initial(lo,hi,prev,o/f'{h}-initial.npz',J(m)['initialSHA']);f=affine(i,m,o/f'{t}-p90-affine-raw-weights.npz',o/f'{h}-affine-raw.npz')
  for c in changes:f=delta(f,o/f'{h}-{c}-delta.npz',o/f'{h}-{c}.npz')
  if t=='1600':f=delta(f,o/f'{h}-shared-repair-v2-delta.npz',o/f'{h}-shared-repair-v2.npz')
  if t=='1630':
   f=delta(f,o/'1630-p90-trunk-arc-delta.npz',o/'1630-p90-trunk-arc.npz');u=P('recovery1226-1700/work');f=delta(f,u/'1700-p90-trap-allfree-lp-delta.npz',u/'1700-p90-trap-allfree-lp.npz')
  if t in ['1630','1730']:j=P('recovery1226-1730/work');proof=j/f'1730-p90-trap-0-{hi}-own-proof.json'
  else:j=o;proof=o/f'{t}-p90-trap-0-{hi}-own-proof.json'
  dst=j/joinname;join(prev,f,dst,proof);prev=dst;gc.collect()
 return prev
if __name__=='__main__':run()
