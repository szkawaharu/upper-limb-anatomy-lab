"""Directional gradient of artificial visible same-parent crease cosine.
Target original-planar child edges, not native atlas anatomical ridges.
Preserve source owner and medial local patch; nonworsening constraints
for all measured visible artificial creases follow in optimizer."""
from pathlib import Path
import json,hashlib,numpy as np
D=Path('../grid1400');G=Path('../grid0600');p=D/'middle-shoulder-gap-b0130-hybrid-part';S=.00555;q=json.load(open(p/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
def rd(fn,t,h):b=(p/f'middle-{fn}.bin').read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,3)
X=rd('source-mm','<f8','sourceMmSHA');V=rd('decoded','<f8','decodedSHA')/S;F=rd('faces','<u4','facesSHA');z=np.load('research/20270101-0130/middle-shoulder-gap-b0130.npz')
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
def normg(t):
 u=t[1]-t[0];v=t[2]-t[0];n=np.cross(u,v);L=np.linalg.norm(n);assert L>1e-12;return u,v,n/L,L
def grad_cos(t,other):
 u,v,n,L=normg(t);c=n@other;g=(other-c*n)/L;gb=np.cross(v,g);gc=np.cross(g,u);return np.array([-gb-gc,gb,gc])
rows=json.load(open(G/'middle-visible-crease-witness0600.json'));seen=set();guides=[];chosen=[]
for r in sorted(rows,key=lambda x:-x['dihedralDeg']):
 if r['dihedralDeg']<30:continue
 a,b=r['adjacentFaces'];i0,i1=F[a],F[b];A,B=V[i0],V[i1];n0=normg(A)[2];n1=normg(B)[2];cos=np.clip(n0@n1,-1,1);assert abs(float(np.rad2deg(np.arccos(cos)))-r['dihedralDeg'])<1e-6
 src=np.asarray(r['sourceMidMm']);k=tuple(np.floor(src/2).astype(int))
 if k in seen:continue
 ids=np.r_[i0,i1];g=np.r_[grad_cos(A,n1),grad_cos(B,n0)];ui=np.unique(ids);v=np.zeros((len(ui),3));np.add.at(v,np.searchsorted(ui,ids),g);j,w=weights(X[ui],z['lo'],z['n'],4.);free=np.sum(w*~np.isin(j,z['pinScapula']),axis=1);norm=np.linalg.norm(v,axis=1)
 if np.max(free)<.2 or not (norm>1e-10).any():continue
 seen.add(k);chosen.append(r);scale=max(norm.sum(),1e-9)
 for i,n0,f0 in zip(range(len(ui)),norm,free):
  if n0<1e-10 or f0<.05:continue
  guides.append(dict(source=X[ui[i]].tolist(),current=V[ui[i]].tolist(),safeDelta=(v[i]/n0*.2).tolist(),weight=float((r['dihedralDeg']-20)*n0/scale),sourceParent=r['sourceParent'],adjacentFaces=r['adjacentFaces']))
 if len(chosen)>=35:break
q=dict(scope=__doc__,candidate='middle-shoulder-gap-b0130',guideCount=len(guides),selectedCreases=len(chosen),rows=guides,criteria='same original planar parent, native ID-visible over30deg; all measured visible creases guarded',releaseReady=False);(G/'middle-crease-guide0600.json').write_text(json.dumps(q,indent=2));print('chosen',len(chosen),'guide vectors',len(guides))
