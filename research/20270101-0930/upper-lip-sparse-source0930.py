"""Exact adaptive source tessellation for one-node lip correction.
Keep full cut triangles on every prior face with nonzero rational
changed-node support. Unchanged affine prior faces are restored, with
all kept-edge subdivisions propagated exactly and triangulated without
new coordinates. Copy exact existing split vertex bytes; original parent
and source owner identities preserved. Ideal piecewise-affine geometry
same; rounded mesh contact/normals/native visual still separate."""
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict
import numpy as np,json,gzip,hashlib,sys
G=Path('../grid0100');D=Path('../grid1400');O=Path('../grid0930/upper-lip-sparse100');O.mkdir(exist_ok=True)
P=G/'upper-lip-h6-base0930-source0930';P0=G/'upper-contact-h3-base0100-source0100';a=np.load(P/'source.npz');old=np.load(P0/'source.npz');rec=json.load(open(P/'receipt.json'));r0=json.load(open(P0/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
F=a['faces'];prior=a['priorHybridChildren'];Fprev=old['faces'];pa0=old['parents'];assert H(F.tobytes())==rec['facesSHA'] and H(Fprev.tobytes())==r0['facesSHA'] and np.array_equal(a['parents'],pa0[prior])
X0=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);raw=(P/'new-exact.json.gz').read_bytes();assert H(raw)==rec['coordsGzipSHA'];C=[tuple(Q(float(v))for v in p)for p in X0]+[tuple(Q(v)for v in p)for p in json.loads(gzip.decompress(raw))];assert len(C)==len(a['sourceMm'])
z=np.load(G/'upper-lip-h6-base0930.npz');v=np.load(G/'upper-lip-h6-100-0930.npz');changedNodes=set(np.flatnonzero(np.any(z['field']!=v['field'],axis=1)).tolist());assert len(changedNodes)==1 and not (changedNodes&set(z['fixed'].tolist()))
lo=tuple(Q(float(x))for x in z['lo']);n=tuple(int(x)for x in z['n']);h=Q(float(z['step']));hi=tuple(lo[k]+h*(n[k]-1)for k in range(3));stride=[n[1]*n[2],n[2],1]
def moved(p):
 if not all(lo[k]<=p[k]<=hi[k]for k in range(3)):return False
 t=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,t[k]//1)for k in range(3)];u=[t[k]-cell[k]for k in range(3)];order=sorted(range(3),key=lambda k:-u[k]);w=[1-u[order[0]],u[order[0]]-u[order[1]],u[order[1]]-u[order[2]],u[order[2]]];ids=[sum(cell[k]*stride[k]for k in range(3))]
 for k in order:ids.append(ids[-1]+stride[k])
 return any(i in changedNodes and x!=0 for i,x in zip(ids,w))
M=np.fromiter((moved(p)for p in C),dtype=bool,count=len(C));A=np.fromfile(D/'upper-lip-h6-base0930-part/trap-decoded.bin','<f8').reshape(-1,3);B=np.fromfile(D/'upper-lip-h6-100-0930-part/trap-decoded.bin','<f8').reshape(-1,3);assert np.all(~np.any(A!=B,axis=1)|M)
keep=set(np.unique(prior[M[F].any(1)]).tolist());mask=np.isin(prior,list(keep));assert not M[F[~mask]].any()
# Existing partition lists children by original prior parent in monotonic order.
assert np.all(prior[1:]>=prior[:-1]);count=np.bincount(prior,minlength=len(Fprev));start=np.r_[0,np.cumsum(count)]
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,t):return tuple(x*t for x in a)
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def area(f):p,q,r=[C[int(i)]for i in f];return cross(sub(q,p),sub(r,p))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def onedge(q,a,b):
 d=sub(b,a);ax=next(k for k in range(3)if d[k]);t=(q[ax]-a[ax])/d[ax]
 return t if 0<t<1 and add(a,scale(d,t))==q else None
# Collect every exact boundary subdivision on retained prior faces.
edgePts=defaultdict(dict)
for i in keep:
 ids=list(map(int,Fprev[i]));verts=np.unique(F[start[i]:start[i+1]])
 for k,u in enumerate(ids):
  v=ids[(k+1)%3];e=tuple(sorted((u,v)));x,y=C[e[0]],C[e[1]]
  for j in verts:
   j=int(j)
   if j in ids:continue
   t=onedge(C[j],x,y)
   if t is not None:
    assert t not in edgePts[e] or edgePts[e][t]==j;edgePts[e][t]=j
# Exact ear clipping of convex triangle with collinear perimeter vertices.
def triang(poly,orient):
 z=list(poly);out=[]
 while len(z)>3:
  found=False
  for k in range(len(z)):
   f=(z[k-1],z[k],z[(k+1)%len(z)]);v=area(f)
   if not any(v)or dot(v,orient)<=0:continue
   test=z[:k]+z[k+1:]
   # Reject an ear if its removal would leave an entirely collinear polygon.
   if not any(any(area((test[0],test[i],test[i+1])))for i in range(1,len(test)-1)):continue
   out.append(f);z=test;found=True;break
  assert found
 assert any(area(z))and dot(area(z),orient)>0;out.append(tuple(z));return out
FF=[];PP=[];changedPrior=0;conformPrior=0
for i,f0 in enumerate(Fprev):
 if i in keep:
  tris=F[start[i]:start[i+1]];changedPrior+=1
 else:
  ids=list(map(int,f0));poly=[]
  for k,u in enumerate(ids):
   v=ids[(k+1)%3];e=tuple(sorted((u,v)));poly.append(u);pts=edgePts.get(e,{})
   poly.extend(pts[x]for x in sorted(pts,reverse=u>v))
  if len(poly)==3:tris=[ids]
  else:tris=triang(poly,area(ids));conformPrior+=1
 if i in keep or len(tris)>1:
  vec=area(f0);total=(Q(0),Q(0),Q(0))
  for f in tris:
   w=area(f);assert any(w)and dot(w,vec)>0;total=add(total,w)
  assert total==vec
 FF.extend(tris);PP.extend([int(pa0[i])]*len(tris))
FF=np.asarray(FF,'<u4');PP=np.asarray(PP,'<u4');E=np.sort(FF[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);key=(E[:,0].astype('u8')<<32)|E[:,1].astype('u8');key.sort();assert np.array_equal(key[::2],key[1::2])and np.all(key[1:-1:2]!=key[2::2]);assert np.array_equal(np.unique(PP),np.arange(len(np.fromfile(D/'trap/trap-faces.u32','<u4'))//3))
# Keep all prior B vertices, omit unused new vertices. No new coordinates.
used=np.union1d(np.arange(len(old['sourceMm'])),np.unique(FF));FF=np.searchsorted(used,FF).astype('<u4')
src=np.asarray(a['sourceMm'][used],'<f8');candidate=D/'upper-lip-h6-100-0930-part'
for key0,dt in [('hi','<f4'),('lo','<f4'),('decoded','<f8')]:
 vv=np.fromfile(candidate/f'trap-{key0}.bin',dt).reshape(-1,3)[used];vv.tofile(O/f'trap-{key0}.bin')
src.tofile(O/'trap-source-mm.bin');FF.tofile(O/'trap-faces.bin');PP.tofile(O/'trap-parents.bin');used.astype('<u4').tofile(O/'retainedFullVertices.u32')
# Numerical all-face shape checks on actual exact split decoded copy.
V=np.fromfile(O/'trap-decoded.bin','<f8').reshape(-1,3)/.00555;ta=src[FF];tb=V[FF];norm=lambda x:np.linalg.norm(x,axis=-1);e0=norm(ta-ta[:,[1,2,0]]);e1=norm(tb-tb[:,[1,2,0]]);a0=norm(np.cross(ta[:,1]-ta[:,0],ta[:,2]-ta[:,0]));a1=norm(np.cross(tb[:,1]-tb[:,0],tb[:,2]-tb[:,0]));assert (e0>0).all()and(a0>0).all()and(a1>0).all();er=e1/e0;ar=a1/a0
r={'scope':__doc__,'originalPriorFaces':len(Fprev),'fullRefinedFaces':len(F),'exactSupportAffectedPriorFaces':len(keep),'exactSupportAffectedChildFaces':int(mask.sum()),'conformingAdjacentPriorFaces':conformPrior,'sparseFaces':len(FF),'sparseVertices':len(used),'allPriorParentVectorAreasExact':True,'allUnkeptSourceChildrenZeroExactChangedSupport':True,'closedEdgeIncidence2':True,'allOriginalParentCoverage':True,'edgeViolations':int(((er<.5)|(er>2)).sum()),'areaViolations':int(((ar<.5)|(ar>2)).sum()),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'ownerVerticesPreserved':True,'files':{p.name:H(p.read_bytes())for p in O.glob('*.bin')},'retainedVertexSHA':H((O/'retainedFullVertices.u32').read_bytes()),'releaseReady':False}
(O/'receipt.json').write_text(json.dumps(r,indent=2));print(r)
