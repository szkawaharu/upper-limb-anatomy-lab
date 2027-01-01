"""Source-linked measured135 native-visible pixel witness projection of local
patch displacement. Projection is not a fresh render or silhouette acceptance.
Identify which previously visible edge points can move without original owner
changes; no mandate to hide bone or reshape fixed attachment."""
from pathlib import Path
import json,hashlib,numpy as np
C=Path('../grid0930');D=Path('research/20270101-0930');G=Path('../grid0100');P=Path('../grid1400/upper-contact-h3-bidirectional-b0130-part');S=.00555
q=json.load(open(P/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
def rd(k,t,h):b=(P/('trap-'+k+'.bin')).read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,3)
X=rd('source-mm','<f8','sourceMmSHA');V=rd('decoded','<f8','decodedSHA');F=rd('faces','<u4','facesSHA');z=np.load(G/'upper-lip-h6-base0930.npz');wz=np.load(G/'upper-lip-h6-100-0930.npz');delta=wz['field']-z['field'];assert np.array_equal(delta[z['fixed']],np.zeros_like(delta[z['fixed']]))
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
Z=np.load(C/'upper-new-visible0930.npz');lo=z['lo'];hi=lo+z['step']*(z['n']-1);rows=[]
for kind in Z.files:
 a=Z[kind]
 for yaw in np.unique(a[:,0]):
  v=a[a[:,0]==yaw];group='A'if yaw in [45,90]else'B';rep=json.load(open(C/group/'receipt.json'));f=next(x for x in rep['frames']if x['yaw']==yaw and x['mode']=='upper135'and x['pass']=='identifier');cam=f['camera'];ids=F[v[:,4].astype(int)];w0=v[:,5:8];src=np.einsum('ij,ijk->ik',w0,X[ids]);posed=np.einsum('ij,ijk->ik',w0,V[ids]);inside=((src>=lo-1e-9)&(src<=hi+1e-9)).all(1);j,w=weights(np.clip(src,lo,hi),lo,z['n'],float(z['step']));d=np.einsum('ij,ijk->ik',w,delta[j])*S;d[~inside]=0
  za=np.array([np.sin(cam['yaw'])*np.cos(cam['pitch']),np.sin(cam['pitch']),np.cos(cam['yaw'])*np.cos(cam['pitch'])]);za/=np.linalg.norm(za);xa=np.cross([0,1,0],za);xa/=np.linalg.norm(xa);ya=np.cross(za,xa);dxy=np.c_[d@xa*cam['h']/cam['zoom'],-d@ya*cam['h']/cam['zoom']]
  mov=np.linalg.norm(dxy,axis=1);border=v[:,8]>0;freeSupport=inside&(np.sum(w*np.isin(j,z['free']),axis=1)>1e-12);tip=np.zeros(len(v),bool)
  if kind=='rows' and yaw in [0,315]:tip=(v[:,2]>=np.quantile(v[:,2],.95))&border
  def stat(m):
   return {'points':int(m.sum()),'insidePatch':int((m&inside).sum()),'freeSupport':int((m&freeSupport).sum()),'projectedShiftGT05px':int((m&(mov>.5)).sum()),'maxShiftPx':float(mov[m].max(initial=0)),'meanShiftPx':float(mov[m].mean())if m.any()else 0.,'meanDeltaXpx':float(dxy[m,0].mean())if m.any()else 0.,'meanDeltaYpx':float(dxy[m,1].mean())if m.any()else 0.}
  rows.append(dict(kind=kind,yaw=yaw,all=stat(np.ones(len(v),bool)),visibleBorder=stat(border),rightmostFivePercentBorder=stat(tip)))
q={'scope':__doc__,'mode':'upper-lip-h6-100-0930','rows':rows,'releaseReady':False}
(D/'upper-lip-projection-delta0930.json').write_text(json.dumps(q,indent=2));print(rows)
