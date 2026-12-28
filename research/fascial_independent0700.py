from pathlib import Path as P
import numpy as np,json,hashlib,vtk,io,zipfile,sys
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();S0=P('recovery1229-0430/p53');R=json.load(open(S0/'receipt.json'))
def get(n):
 a=[x for x in S0.rglob(n)if x.name==n];assert len(a)==1,(n,a);return a[0].read_bytes()
AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas')
source=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(source[source.index('class Bone:'):source.index('rows=[]')],'verified Bone helper','exec'))
def sat(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B
 na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);cross=np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3)
 axes=np.concatenate([na[:,None],nb[:,None],cross],1);ln=norm(axes);axes/=np.maximum(ln[:,:,None],1e-30)
 pa=np.einsum('nvi,nki->nkv',A,axes);pb=np.einsum('nvi,nki->nkv',B,axes)
 ga=pa.min(2)-pb.max(2);gb=pb.min(2)-pa.max(2);gap=np.maximum(ga,gb);gap[ln<1e-10]=-np.inf;ix=gap.argmax(1);ii=np.arange(len(A));u=axes[ii,ix]*(np.where(ga[ii,ix]>=gb[ii,ix],1,-1)[:,None])
 return gap[ii,ix],u
# Broad phase covers each triangle's complete bounding sphere then exact AABB.
# Confirm nonseparated SAT pairs independently with VTK. Uncertain pairs are
# recorded separately, rather than interpreting SAT alone as proven contact.
tri=vtk.vtkTriangle.TrianglesIntersect
assert tri([0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[.2,.2,-1.],[.2,.2,1.],[.7,.2,0.])==1
assert tri([0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[2.,2.,0.],[3.,2.,0.],[2.,3.,0.])==0
def enumerate_pairs(A,B,fa=None,fb=None,self_=False):
 ac=A.mean(1);ar=np.max(norm(A-ac[:,None]),axis=1);bc=B.mean(1);br=np.max(norm(B-bc[:,None]),axis=1);tree=cKDTree(bc);hits=set();uncertain=set();aabb=0
 for st in range(0,len(A),500):
  aa=ac[st:st+500];rr=ar[st:st+500];ls=tree.query_ball_point(aa,rr+br.max()+1e-7);ii=np.repeat(np.arange(st,st+len(aa)),[len(x)for x in ls]);jj=np.concatenate([np.asarray(v,int)for v in ls]);ok=norm(ac[ii]-bc[jj])<=ar[ii]+br[jj]+1e-7
  if self_:ok&=ii<jj
  ii=ii[ok];jj=jj[ok];aa=A[ii];bb=B[jj];ok=((aa.min(1)<=bb.max(1)+1e-7)&(bb.min(1)<=aa.max(1)+1e-7)).all(1)
  if self_:ok&=~(fa[ii,:,None]==fb[jj,None,:]).any((1,2))
  ii=ii[ok];jj=jj[ok];aa=A[ii];bb=B[jj];aabb+=len(ii)
  for k in range(0,len(ii),4000):
   i=ii[k:k+4000];j=jj[k:k+4000];a=aa[k:k+4000];b=bb[k:k+4000];gap,_=sat(a,b);sel=gap<=1e-7
   for x,y,ta,tb,d in zip(i[sel],j[sel],a[sel],b[sel],gap[sel]):
    if tri(*ta.tolist(),*tb.tolist()):hits.add((int(x),int(y)))
    else:uncertain.add((int(x),int(y)))
 return hits,uncertain,aabb
def arr(p,k,dtype):
 q=p[k];a=get(q['file'].rsplit('/',1)[-1]);assert H(a)==q['sha'];return np.frombuffer(a,dtype).reshape(-1,3)
def details(x,y):
 h0,u0,n0=x;h1,u1,n1=y;return {'baseIntersections':len(h0),'candidateIntersections':len(h1),'newIntersections':len(h1-h0),'removedIntersections':len(h0-h1),'baseUnresolved':len(u0),'candidateUnresolved':len(u1),'newUnresolved':len(u1-u0),'baseAabb':n0,'candidateAabb':n1,'newIntersectionPairs':sorted(h1-h0),'newUnresolvedPairs':sorted(u1-u0)}
# Actual normal-binding stock meshes at four poses, same source geometry.
from pathlib import Path as P
from PIL import Image
from itertools import combinations
O=P('recovery1229-0700/fascial-independent');O.mkdir(exist_ok=True,parents=True)
raw=P(sys.argv[1]).read_bytes();assert H(raw)=='6e50293edabcb7a633ed676306a40439af708f246695fa303a6a4f2ff2636668';A=zipfile.ZipFile(io.BytesIO(raw))
def actual(n):
 k=[x for x in A.namelist()if x.rsplit('/',1)[-1]==n];assert len(k)==1,n;return A.read(k[0])
receipt=json.loads(actual('receipt.json'));assert receipt['complete'] and len(receipt['frames'])==4
pose=next(x for x in R['source']if x['elev']==101);p=next(x for x in pose['rows']if x['id']=='v60DeltPost');V=arr(p,'rest','<f4').astype(float)/s;F=arr(p,'faces','<u4').astype(int);wb=get(p['weights']['file'].rsplit('/',1)[-1]);assert H(wb)==p['weights']['sha'];w0=np.frombuffer(wb,'<f4');assert len(w0)==len(V)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
norm=lambda a:np.linalg.norm(a,axis=-1)
def area(X):return norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
ar0=area(V);ed0=norm(V[E[:,1]]-V[E[:,0]])
def rat(X):return area(X)/np.maximum(ar0,1e-20),norm(X[E[:,1]]-X[E[:,0]])/np.maximum(ed0,1e-20)
def ex(x):return np.maximum(.5-x,0)+np.maximum(x-2,0)
def shape(Y,C):
 a,b=rat(Y);c,d=rat(C);return {'legacyAreaBad':int((ex(a)>0).sum()),'candidateAreaBad':int((ex(c)>0).sum()),'legacyEdgeBad':int((ex(b)>0).sum()),'candidateEdgeBad':int((ex(d)>0).sum()),'newAreaBad':int(((ex(c)>0)&(ex(a)==0)).sum()),'newEdgeBad':int(((ex(d)>0)&(ex(b)==0)).sum()),'areaWorse':int((ex(c)>ex(a)+1e-5).sum()),'edgeWorse':int((ex(d)>ex(b)+1e-5).sum())}
# Cluster input topology is not a watertight material mesh. Audit topology rather
# than making local material volume claims from a surface proxy.
edges,cnt=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),return_counts=True,axis=0)
topology={'faces':len(F),'vertices':len(V),'boundaryEdges':int((cnt==1).sum()),'nonManifoldEdges':int((cnt>2).sum())}
# Independent shared-feature certificate: signed rays on opposite sides of a
# separating plane through common vertex/edge. Uncertain pairs remain unresolved.
def unit(a):
 n=norm(a);return a/np.maximum(n[...,None],1e-20)
inc={}
for i,face in enumerate(F):
 for v in face:inc.setdefault(int(v),[]).append(i)
pp=sorted({(i,j)for ids in inc.values()for i,j in combinations(ids,2)})
buckets={1:[],2:[]}
for i,j in pp:
 a0=F[i];b0=F[j];ss=np.intersect1d(a0,b0)
 if len(ss) in (1,2):buckets[len(ss)].append((i,j,ss,np.setdiff1d(a0,ss),np.setdiff1d(b0,ss)))
def shared(X):
 out=set()
 for k,rr in buckets.items():
  for st in range(0,len(rr),4096):
   rows=rr[st:st+4096];S=X[np.stack([r[2]for r in rows])];A=X[np.stack([r[3]for r in rows])];B=X[np.stack([r[4]for r in rows])]
   if k==1:
    v=np.concatenate([S-A,B-S],axis=1);u=unit(v);cands=[u,u.sum(1)[:,None]];cands.append(np.stack([u[:,i]+u[:,j]for i,j in combinations(range(4),2)],axis=1));n=np.stack([np.cross(u[:,j]-u[:,i],u[:,l]-u[:,i])for i,j,l in combinations(range(4),3)],axis=1);cands.extend([n,-n]);axes=unit(np.concatenate(cands,axis=1));margin=np.einsum('nri,nki->nrk',v,axes).min(1).max(1)
   else:
    e=unit(S[:,1]-S[:,0]);av=A[:,0]-S[:,0];bv=B[:,0]-S[:,0];ap=av-(av*e).sum(1)[:,None]*e;bp=bv-(bv*e).sum(1)[:,None]*e;n=unit(unit(bp)-unit(ap));margin=np.minimum(-(av*n).sum(1),(bv*n).sum(1))
   out.update((int(rows[j][0]),int(rows[j][1]))for j in np.flatnonzero(margin<=1e-8))
 return out
weights={}
for r in receipt['binding']['rows']:
 b=actual(r['tag']+'-weights.f32');assert H(b)==r['weightSHA'];w=np.frombuffer(b,'<f4');assert len(w)==len(w0) and np.array_equal(w[w0==1],w0[w0==1])
 weights[r['tag']]=w
rows=[]
for frame in receipt['frames']:
 e=frame['elev'];states=frame['states'];Yb=actual(f'{e}-legacy-positions.f32');assert H(Yb)==states['legacy']['positionSHA'];Y=np.frombuffer(Yb,'<f4').reshape(-1,3).astype(float)/s
 if e==101:assert H(Yb)==p['positions']['sha']
 # Read exact screenshot bytes independently, don't rely on browser capture success alone.
 imgs={tag:np.array(Image.open(io.BytesIO(actual(f'{e}-{tag}.png'))).convert('RGB'),dtype=int)for tag in ['legacy','legacyFixedReg','core2','core5','legacy-shoulder','legacyFixedReg-shoulder','core2-shoulder','core5-shoulder','legacy-return']}
 diff=lambda a,b:int(np.any(imgs[a]!=imgs[b],axis=2).sum())
 assert diff('legacy','legacy-return')==0
 bones={k:Bone(fn,frame['prep']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
 for mode,w in weights.items():
  s0=states[mode];bb=actual(f'{e}-{mode}-positions.f32');assert H(bb)==s0['positionSHA'];C=np.frombuffer(bb,'<f4').reshape(-1,3).astype(float)/s
  assert np.array_equal(Y[w0==1],C[w0==1]);assert s0['originCount']==int((w==0).sum()) and s0['insertionCount']==235
  # dense source samples near the new virtual attachment, plus all vertices,
  # edge midpoints, face centroids, measured against same original geometry.
  sel=(w==0);ff=F[sel[F].any(1)];bar=np.array([[i/4,j/4,1-(i+j)/4]for i in range(5)for j in range(5-i)])
  def sample(X):return np.r_[X,X[E].mean(1),X[F].mean(1),(X[ff[:,None,:]]*bar[None,:,:,None]).sum(2).reshape(-1,3)]
  SV,SY,SC=[sample(X)for X in [V,Y,C]]
  rec={'elev':e,'candidate':mode,'candidateSHA':H(bb),'sourceGeometryIdentical':True,'legacyInsertionExact':True,'candidateOriginCount':int(sel.sum()),'shape':shape(Y,C),'normalChangedPixels':diff('legacy',mode),'highlightChangedPixels':diff('legacy-shoulder',mode+'-shoulder'),'ordinaryReturnDiff':0,'bone':{},'pairs':[]}
  for k,B in bones.items():
   rest=np.maximum(-B.signed(SV,False),0);old=np.maximum(-B.signed(SY),0)-rest;new=np.maximum(-B.signed(SC),0)-rest
   rec['bone'][k]={'oldMax':float(old.max()),'newMax':float(new.max()),'oldOver01':int((old>.1).sum()),'newOver01':int((new>.1).sum()),'newViolations':int(((new>.1)&(old<=.1)).sum()),'worse':int((new>np.maximum(old,.1)+1e-6).sum())}
  if e==101:
   for x in pose['rows']:
    if x['id']=='v60DeltPost':continue
    Vb=arr(x,'positions','<f4').astype(float)/s;G=arr(x,'faces','<u4').astype(int);a=details(enumerate_pairs(Y[F],Vb[G]),enumerate_pairs(C[F],Vb[G]));a['id']=x['id'];rec['pairs'].append(a)
   a=details(enumerate_pairs(Y[F],Y[F],F,F,True),enumerate_pairs(C[F],C[F],F,F,True));a['id']='self-nonshared';rec['pairs'].append(a)
   shared0=shared(Y);shared1=shared(C);rec['shared']={'oldUnresolved':len(shared0),'newUnresolved':len(shared1-shared0),'removedUnresolved':len(shared0-shared1),'newPairs':sorted(shared1-shared0)}
  rows.append(rec);print(json.dumps({**{k:v for k,v in rec.items()if k not in ('pairs','shared')},'pairs':[{k:v for k,v in p0.items()if not k.endswith('Pairs')}for p0 in rec['pairs']if p0['newIntersections']or p0['newUnresolved']],'shared':({k:v for k,v in rec['shared'].items()if k!='newPairs'}if 'shared'in rec else None)}),flush=True)
  (O/'receipt.json').write_text(json.dumps({'scope':'Independent normal-cluster geometry, static source pair/bone/screenshot checks. Local material volume and continuous joint motion not certified.','topology':topology,'rows':rows,'complete':len(rows)==12,'releaseReady':False},indent=2))

