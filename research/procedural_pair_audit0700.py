"""Procedural actual GPU uploaded geometry additional simultaneous right body comparison."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk,sys
from scipy.spatial import cKDTree
norm=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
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
def details(x,y):
 h0,u0,n0=x;h1,u1,n1=y;return {'baseIntersections':len(h0),'candidateIntersections':len(h1),'newIntersections':len(h1-h0),'removedIntersections':len(h0-h1),'baseUnresolved':len(u0),'candidateUnresolved':len(u1),'newUnresolved':len(u1-u0),'baseAabb':n0,'candidateAabb':n1,'newIntersectionPairs':sorted(h1-h0),'newUnresolvedPairs':sorted(u1-u0)}

D=P('recovery1229-0700');P0=D/'procedural';R=json.load(open(P0/'receipt.json'));assert R['complete']
if len(sys.argv)>1 and sys.argv[1]=='fascial':
 A=D/'fascialactual';r=json.load(open(A/'receipt.json'));assert r['complete'];X=P('recovery1229-0430/p53');z=json.load(open(X/'receipt.json'));p=next(a for a in next(y for y in z['source']if y['elev']==101)['rows']if a['id']=='v60DeltPost');F=np.fromfile(X/p['faces']['file'],'<u4').reshape(-1,3).astype(int)
 specs=[]
 for f in r['frames']:
  e=f['elev'];proc=next(a for a in R['frames']if a['elev']==e);assert proc['meta']['bones']==f['prep']['bones'] and proc['meta']['fullPose']==f['prep']['fullPose'] and proc['meta']['camera']==f['prep']['camera']
  specs.append((e,A/f'{e}-legacy-positions.f32',[(m,A/f'{e}-{m}-positions.f32')for m in ['legacyFixedReg','core2','core5']],proc))
else:
 X=P('recovery1229-0530');F=np.load(X/'link-restsafe/v60DeltPost-link.npz')['faces'].astype(int);proc=next(a for a in R['frames']if a['elev']==101)
 A=D/'selfdualactual'/'self100';source=json.load(open(A/'receipt.json'));f=source['frames'][0];assert proc['meta']['bones']==f['prep']['bones'] and proc['meta']['fullPose']==f['prep']['fullPose'] and proc['meta']['camera']==f['prep']['camera']
 specs=[(101,X/'restsafe-actual/101-v60DeltPost-linear.f32',[('self100',P('recovery1229-0630/selfsupport/101-kv100.0.f32')),('dual45',P('recovery1229-0630/dualrefine/101-kv45.0.f32'))],proc)]
def position(p):return np.fromfile(p,'<f4').reshape(-1,3).astype(float)/.00555
out=[]
for e,base,candidates,proc in specs:
 Y=position(base);Cs={k:position(p)for k,p in candidates};assert all(X.shape==Y.shape for X in Cs.values());rows={k:[]for k in Cs};bmin=Y.min(0);bmax=Y.max(0)
 for q in proc['rows']:
  assert q['uploadExact'] and not q['skin'];name=q['name'];a=(P0/f'{e}-{name}-positions.f32').read_bytes();b=(P0/f'{e}-{name}-faces.u32').read_bytes();assert H(a)==q['positionsSHA'] and H(b)==q['facesSHA'];Z=np.frombuffer(a,'<f4').reshape(-1,3).astype(float)/.00555;G=np.frombuffer(b,'<u4').reshape(-1,3).astype(int);B=Z[G]
  lo,hi=Z.min(0),Z.max(0)
  overlap=lambda C:bool(((C.min(0)<=hi+1e-7)&(lo<=C.max(0)+1e-7)).all())
  baseline=enumerate_pairs(Y[F],B)if overlap(Y)else (set(),set(),0)
  for k,C in Cs.items():
   rr=details(baseline,enumerate_pairs(C[F],B)if overlap(C)else (set(),set(),0));rr['id']=name;rows[k].append(rr)
 for k,r in rows.items():
  res={'elev':e,'candidate':k,'proceduralActualCount':len(proc['rows']),'newIntersections':sum(x['newIntersections']for x in r),'newUnresolved':sum(x['newUnresolved']for x in r),'baseIntersections':sum(x['baseIntersections']for x in r),'candidateIntersections':sum(x['candidateIntersections']for x in r),'rows':r};out.append(res);print(json.dumps({**{j:v for j,v in res.items()if j!='rows'},'changed':[(x['id'],x['baseIntersections'],x['candidateIntersections'],x['newIntersections'],x['newUnresolved'])for x in r if x['baseIntersections']or x['candidateIntersections']or x['newUnresolved']]}),flush=True)
  (D/('fascial-procedural-pairs.json'if len(sys.argv)>1 else 'previous-procedural-pairs.json')).write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))

