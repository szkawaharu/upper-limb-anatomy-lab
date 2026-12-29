"""Exact shared-simplex self-contact for native F32 knots; exact integer
orientation/cone rays for noncoplanar triangles, original rational clipping
fallback for coplanar or degenerate cases. Nonadjacent sampled broadphase
uses original SAT/VTK then exact rational for potential pairs.
No continuous or whole-body qualification."""
import numpy as np,json,hashlib,sys,time
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from scipy.spatial import cKDTree
import vtk
R=Path('research');H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);EPS=1e-7;S=.00555
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'))
s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('cfg=json.loads')],'old SAT/broadphase helper','exec'))
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');qpath=Path('/tmp/ramp0530.npz');assert hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest()=='422793bec4baebbbe17cafb48b20bdbb4d3e1e2ae2982c2a8db17148b4ec61ee';q=np.load(qpath);F=p['sourceFaces'];C=p['classes'];A=p['anglesDeg'];B=p['nodesWorldFloat32'];I=q['index'];V=q['position'];Z=B.copy();Z[:,I]=V;assert np.array_equal(B[:,C!=0],Z[:,C!=0]);cf=np.flatnonzero(np.isin(F,I).any(1));br=[[]for _ in range(len(C))]
for i,f in enumerate(F):
 for v in f:br[v].append(i)
pairs=set()
for i in cf:
 for v in F[i]:
  for j in br[v]:
   if i!=j:pairs.add(tuple(sorted((int(i),int(j)))))
P=np.array(sorted(pairs),int);fa=F[P[:,0]];fb=F[P[:,1]];same=(fa[:,:,None]==fb[:,None,:]);cnt=same.sum((1,2));assert set(cnt)<= {1,2};edge=np.flatnonzero(cnt==2);vtx=np.flatnonzero(cnt==1)
ea=fa[edge][~same[edge].any(2)].reshape(-1);eb=fb[edge][~same[edge].any(1)].reshape(-1)
common=fa[vtx][same[vtx].any(2)].reshape(-1);va=fa[vtx][~same[vtx].any(2)].reshape(-1,2);vb=fb[vtx][~same[vtx].any(1)].reshape(-1,2)
def icross(a,b):return np.stack([a[...,1]*b[...,2]-a[...,2]*b[...,1],a[...,2]*b[...,0]-a[...,0]*b[...,2],a[...,0]*b[...,1]-a[...,1]*b[...,0]],-1)
def idot(a,b):return np.sum(a*b,axis=-1)
def exactints(v):
 non=v[v!=0];k=max(0,24-int(np.frexp(np.abs(non))[1].min()));d=np.ldexp(v.astype(float),k);assert np.max(np.abs(d))<2**62
 a=d.astype(np.int64);assert np.array_equal(np.ldexp(a.astype(float),-k).astype('<f4'),v);return a.astype(object)
def rbad(v,i,j):
 a,b=F[i],F[j];com=set(a)&set(b);t,l=classify(v[a],v[b]);expect=Q(0)
 if len(com)==2:
  u,w=map(lambda k:exact([v[k]])[0],sorted(com));expect=norm2(sub(u,w))
 return t=='degenerate' or t=='area' or (len(com)==1 and t=='segment')or(len(com)==2 and(t!='segment'or l!=expect))
def shared(v,verify=False):
 u=exactints(v);tri=u[F];n=icross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]);an=n[P[:,0]];bn=n[P[:,1]];deg=~np.any(an!=0,1)|~np.any(bn!=0,1);noncop=np.any(icross(an,bn)!=0,1);bad=deg.copy();fallback=~noncop&~deg
 # shared edge in two nonparallel planes has exact edge as complete intersection.
 # common vertex: intersect each triangle cone with the other's plane to get
 # exact ray or isolated point; opposite rays cannot overlap beyond vertex.
 ids=vtx[noncop[vtx]&~deg[vtx]];j=np.flatnonzero(noncop[vtx]&~deg[vtx])
 a=u[va[j]]-u[common[j],None];b=u[vb[j]]-u[common[j],None];da=idot(a,bn[ids,None]);db=idot(b,an[ids,None])
 def rays(vec,d):
  same=(d[:,0]>0)&(d[:,1]>0)|(d[:,0]<0)&(d[:,1]<0);both=(d[:,0]==0)&(d[:,1]==0);assert not both.any()
  # This sum chooses the zero-side vertex when exactly one d is zero.
  r=vec[:,0]*np.abs(d[:,1,None])+vec[:,1]*np.abs(d[:,0,None])
  return same,r
 sa,ra=rays(a,da);sb,rb=rays(b,db);both=~sa&~sb;assert np.all(idot(ra[both],rb[both])!=0)
 bad[ids[both]]=idot(ra[both],rb[both])>0
 for k in np.flatnonzero(fallback):bad[k]=rbad(v,*P[k])
 if verify:
  rng=np.random.default_rng(530);sel=np.unique(np.r_[rng.choice(len(P),1000,replace=False),np.flatnonzero(bad),np.flatnonzero(fallback)]);assert all(bool(bad[k])==rbad(v,*P[k])for k in sel)
  print('independent rational check',len(sel),flush=True)
 return set(map(tuple,P[bad])),{'pairs':len(P),'edge':len(edge),'vertex':len(vtx),'degenerate':int(deg.sum()),'coplanarFallback':int(fallback.sum()),'exactFast':int((~fallback).sum())}
def nonadj(v):
 t=v.astype(float)/S;triangles=t[F];h=set();u=set();count=0;exactCount=0
 for ii,jj in broad(triangles[cf],triangles):
  i=cf[ii];j=jj;ok=(i!=j)&~(F[i,:,None]==F[j,None,:]).any((1,2));i,j=i[ok],j[ok];count+=len(i)
  for k in range(0,len(i),3000):
   aa=i[k:k+3000];bb=j[k:k+3000];g=sat(triangles[aa],triangles[bb]);sel=g<=EPS
   for x,y in zip(aa[sel],bb[sel]):
    xy=tuple(sorted((int(x),int(y))))
    if xy in h or xy in u:continue
    kind,_=classify(v[F[x]],v[F[y]]);exactCount+=1
    if kind=='degenerate':u.add(xy)
    elif kind!='separated':h.add(xy)
 return h,u,count,exactCount
out={'scope':__doc__,'candidateSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'sourceSHA':str(q['sourceSHA']),'changedFaces':len(cf),'shared':[],'nonadjacent':[],'releaseReady':False}
o=Path('../stage/research/20261230-0530/ramp-self-'+('all' if '--all' in sys.argv else 'seven')+'0530.json')
chosen=np.arange(len(A))if '--all'in sys.argv else np.flatnonzero(A*2==np.round(A*2))
for i in chosen:
 b,bc=shared(B[i],i in [0,len(A)-1]);z,zc=shared(Z[i],i in [0,len(A)-1]);new=z-b;old=b-z
 row={'angle':float(A[i]),'baseline':len(b),'candidate':len(z),'new':len(new),'removed':len(old),'newPairs':sorted(new),'baseDetail':bc,'candidateDetail':zc};out['shared'].append(row);print('shared',row['angle'],row['new'],row['removed'],bc,zc,flush=True)
 if '--all' not in sys.argv:
  b,u,cc,ee=nonadj(B[i]);z,v,dd,ff=nonadj(Z[i]);row={'angle':float(A[i]),'base':len(b),'candidate':len(z),'new':len(z-b),'removed':len(b-z),'newPairs':sorted(z-b),'newUncertain':len(v-u),'uncertainPairs':sorted(v-u),'broadPairs':[cc,dd],'exactTests':[ee,ff]};out['nonadjacent'].append(row);print('nonadj',row,flush=True)
 o.write_text(json.dumps(out,indent=2))
out['complete']=True;o.write_text(json.dumps(out,indent=2));print('summary',sum(x['new']for x in out['shared']),sum(x['new']for x in out['nonadjacent']),flush=True)
