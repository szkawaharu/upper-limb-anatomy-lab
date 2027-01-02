"""Exact cross-contact of fixed, conservative occupied patch boundary cells.
If their fixed mapped faces intersect despite source separation, an
injective shared ambient map cannot hold this conservative cross-section
seam. This is not proof of actual anatomical surface intersection because
occupied masks deliberately retain ambiguous cells.
"""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,itertools,time
O=Path('../grid2000');p=O/'phase1-occupied-boundary-exact2000.json.gz';q=json.loads(gzip.decompress(p.read_bytes()));lo=tuple(Q(v)for v in q['lo']);h=Q(q['h']);n=tuple(q['n']);F={int(i):tuple(Q(v)for v in y)for i,a,y in q['forms']if not a};z=np.load(O/'phase1-boundary-exact2000-occupied-mask.npz')
def boundary_faces(mask):
 faces=[]
 for ax in range(3):
  qq=[k for k in range(3)if k!=ax]
  for side in [0,n[ax]-1]:
   sl=[slice(None)]*3;sl[ax]=0 if side==0 else -1
   for u,v in np.argwhere(mask[tuple(sl)]):
    def vtx(a,b):
     zz=np.zeros(3,int);zz[ax]=side;zz[qq]=[u+a,v+b];return int(np.ravel_multi_index(tuple(zz),n))
    a,b,c,d=vtx(0,0),vtx(1,0),vtx(0,1),vtx(1,1);faces.extend([(a,b,d),(a,d,c)])
 return np.array(faces,int)
a=boundary_faces(z['mid']|z['post']);b=boundary_faces(z['serratus']);assert all(i in F for i in np.r_[a.ravel(),b.ravel()]);assert not np.intersect1d(a.ravel(),b.ravel()).size
# Exact triangle predicate reused from independently verified source contact
# audit. Input here are exact rational node maps, not rounded float32 meshes.
s=Path('research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q,'Fraction':Q,'np':np};exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'source-exact','exec'),ns);classifyQ=ns['classifyQ']
def exact_box(ff):
 T=[F[i]for i in ff];return tuple(min(t[k]for t in T)for k in range(3)),tuple(max(t[k]for t in T)for k in range(3))
A=[exact_box(ff)for ff in a];B=[exact_box(ff)for ff in b];Al=np.array([[float(x)for x in l]for l,h0 in A]);Ah=np.array([[float(x)for x in h0]for l,h0 in A]);Bl=np.array([[float(x)for x in l]for l,h0 in B]);Bh=np.array([[float(x)for x in h0]for l,h0 in B]);counts={};witness=[];candidates=0
for i in range(len(a)):
 # All coordinates bounded <1e4mm; 1e-9 margin safely exceeds float
 # rounding error in AABB screening. Recheck exact boxes before predicate.
 js=np.flatnonzero(((Al[i]<=Bh+1e-9)&(Ah[i]>=Bl-1e-9)).all(1))
 for j in js:
  l,h0=A[i];l2,h2=B[j]
  if any(x>y or z>w for x,y,z,w in zip(l,h2,l2,h0)):continue
  candidates+=1;aa=[F[k]for k in a[i]];bb=[F[k]for k in b[j]];cl=classifyQ(aa,bb)[0];counts[cl]=counts.get(cl,0)+1
  if cl!='separated'and len(witness)<20:witness.append(dict(classification=cl,deltoidNodeIds=a[i].tolist(),serratusNodeIds=b[j].tolist(),deltoidTarget=[[str(v)for v in x]for x in aa],serratusTarget=[[str(v)for v in x]for x in bb]))
r=dict(scope=__doc__,deltoidPatchBoundaryFaces=len(a),serratusPatchBoundaryFaces=len(b),pairAABBExactCandidates=candidates,classificationCounts=counts,witness=witness,provesFixedBoundaryNoninjective=any(k not in ['separated','degenerate']and v for k,v in counts.items()),releaseReady=False)
print({k:v for k,v in r.items()if k!='witness'},flush=True);(O/'occupied-boundary-contact2000.json').write_text(json.dumps(r,indent=2)+'\n')
