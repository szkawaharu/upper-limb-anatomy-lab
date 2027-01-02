"""Exact boundary certificate for minimum tested zero-contact full-volume
seam with positive numerical reference-angle necessary screen. All
material cross-section node values and static raw proxy points fixed.
No anatomical owner change; no full-field or release acceptance.
"""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,itertools,math,hashlib,time
src=Path('research/20270102-2000/seam-location-search2000.py').read_text();exec(src[:src.index('# Every box')])
box=next(r for r in json.load(open(O/'seam-location-search2000.json'))['boxes']if r['box']==32);ref=next(r for r in json.load(open(O/'seam-reference-screen2000.json'))['results']if r['box']==32)
assert box['intersecting']==0 and box['boundaryNodeConflicts']==0 and ref['properRotationMin']>.005
lo0=tuple(Q(v)for v in box['lo']);hi0=tuple(Q(v)for v in box['hi']);ll=np.array([int((v-origin[k])/h)for k,v in enumerate(lo0)]);rr=np.array([int((v-origin[k])/h)for k,v in enumerate(hi0)]);n=tuple((rr-ll+1).tolist());shape0=tuple(np.array(n)-1)
dmask,fa=boundary(D,ll,rr);smask,fb=boundary(S,ll,rr);mask=dmask|smask;assert not(dmask&smask).any()
nd=sorted(set(itertools.chain(*fa)));ns=sorted(set(itertools.chain(*fb)));assert not set(nd)&set(ns)
eq=[(source(i),target(0,i))for i in nd]+[(source(i),target(1,i))for i in ns]
# Reconstruct exact original source static proxies, no new source owners.
raw=np.fromfile('../grid1830/serratus/rawAtlas.bin','<f8').reshape(-1,3);proxy=np.fromfile('../grid1830/serratus/proxyStatic.bin','u1').astype(bool);assert proxy.sum()==56829;raw=raw[proxy];scale=Q(111,20000)
def canon(v):
 x,y,z=[Q(float(a))for a in v];return (-(x+14),Q(17,10)/scale+z-1341,y+72+Q(2,25)/scale)
rawmm=np.c_[-(raw[:,0]+14),1.7/float(scale)+raw[:,2]-1341,raw[:,1]+72+.08/float(scale)]
sel=((rawmm>=np.array(lo0,float)-1e-8)&(rawmm<=np.array(hi0,float)+1e-8)).all(1)
static=[canon(v)for v in raw[sel]];static=[p for p in static if all(a<=v<=b for a,b,v in zip(lo0,hi0,p))];assert len(static)==ref['staticRaw']
for p in static:assert mS.eval(p)==p;eq.append((p,p))
# Original deltoid fixed owner-node supports are outside; because charts
# are nested, old true point attachments remain in unchanged surrounding map.
zz=np.load(G/'deltoid-fresh1351900.npz');dlo=tuple(Q(float(v))for v in zz['lo']);dn=tuple(map(int,zz['n']));dh=Q(float(zz['step']));pin=np.union1d(zz['pinScapula'],zz['pinHumerus'])
for i in pin:
 v=np.unravel_index(int(i),dn);p=tuple(dlo[k]+dh*int(v[k])for k in range(3));assert not all(a<=t<=b for a,b,t in zip(lo0,hi0,p))
# No tetra of either old chart straddles a new H1.5 simplex interior
# in canonical aligned lattice; exact boundary-face node equality gives
# full P1 trace identity for every retained material side face.
for m in [mD,mS]:
 assert (m.h/h).denominator==1 and all(((lo0[k]-m.lo[k])/h).denominator==1 for k in range(3))
# Exact elimination and substitution.
rows={};support=set();ts=time.time()
for k,(p,y) in enumerate(eq):
 a=weights(p,lo0,n,h);support.update(a);b=list(y)
 while a:
  i=min(a);v=a[i]
  if i not in rows:
   a={j:x/v for j,x in a.items()};b=[x/v for x in b];rows[i]=(a,b);break
  old,rhs=rows[i]
  for j,x in old.items():
   u=a.get(j,Q(0))-v*x
   if u:a[j]=u
   else:a.pop(j,None)
  b=[x-v*z for x,z in zip(b,rhs)]
 else:assert all(x==0 for x in b),(k,b)
free=support-set(rows);forms={i:({i:Q(1)},[Q(0)]*3)for i in free}
for i,(a,b) in sorted(rows.items(),reverse=True):
 c0={};bb=b.copy()
 for j,v in a.items():
  if j==i:continue
  f,r=forms[j];bb=[x-v*y for x,y in zip(bb,r)]
  for k,x in f.items():
   w=c0.get(k,Q(0))-v*x
   if w:c0[k]=w
   else:c0.pop(k,None)
 forms[i]=(c0,bb)
for p,y in eq:
 w=weights(p,lo0,n,h);c0={};b=[Q(0)]*3
 for i,v in w.items():
  f,r=forms[i];b=[u+v*x for u,x in zip(b,r)]
  for j,x in f.items():c0[j]=c0.get(j,Q(0))+v*x
 assert all(v==0 for v in c0.values())and tuple(b)==y
forced={i:y for i,(a,y)in forms.items()if not a}
# Exact material boundary node target assignments and occupied cell mask.
np.savez_compressed(O/'seam32-occupied-mask.npz',mat=mask,deltoid=dmask,serratus=smask,lo=list(map(float,lo0)),n=n,step=float(h))
p0=dict(scope=__doc__,lo=[str(v)for v in lo0],hi=[str(v)for v in hi0],h=str(h),n=n,referenceRotation=ref['properRotation'],eq=[[[str(v)for v in p],[str(v)for v in y]]for p,y in eq],forms=[[i,[[j,str(v)]for j,v in sorted(a.items())],[str(v)for v in y]]for i,(a,y)in sorted(forms.items())],occupiedMaskSHA=hashlib.sha256((O/'seam32-occupied-mask.npz').read_bytes()).hexdigest(),releaseReady=False)
payload=gzip.compress(json.dumps(p0,separators=(',',':')).encode(),mtime=0);(O/'seam32-boundary-exact2000.json.gz').write_bytes(payload)
r=dict(scope=__doc__,certificateSHA=hashlib.sha256(payload).hexdigest(),box=32,deltoidBoundaryNodes=len(nd),serratusBoundaryNodes=len(ns),staticRaw=len(static),allEquations=len(eq),exactRank=len(rows),supportNodes=len(support),freeSupport=len(free),exactForcedNodes=len(forced),allEquationsExactSymbolicRecheck=True,materialCells=int(mask.sum()),emptyCells=int((~mask).sum()),fullTets=int(mask.size*6),releaseReady=False,seconds=time.time()-ts)
(O/'seam32-boundary-export2000.json').write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
