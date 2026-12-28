"""Research diagnostic: transport exact prior neutral local delta to the actual
native 50/52.5/55-degree surface, preserving all other float32 vertices. Compare
to the unmodified exact pose (itself diagnostic, not released). Static only;
no clinical or whole-body continuous acceptance."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path as P
import sys,json,hashlib,struct,subprocess,time
import numpy as np
sys.path.insert(0,'recovery1228-1200')
from neutral_context1200 import *
W=P('recovery1228-2300'); W0=P('recovery1228-2230'); C=W0/'native-payload'; D0=P('recovery1228-1330/lat-sheet-raw-all1330.npz'); D1=P('recovery1228-2130/neutral-joint-blend1-exact-local2130.npz'); M=J(D1.with_suffix('.json'))
assert H(D0)=='e497ca916dd6dc635b65f0050b39409d13deca011c44956e4269fe9ff1196828' and H(D1)==M['localSHA']
z=np.load(D0);a=np.load(D1);X,F,lab=z['X'],z['F'],z['labels'];ids,fix=a['ids'],a['fixedIDs'];Q=X.copy();Q[ids]=a['nodes']
sha=lambda x:hashlib.sha256(x.tobytes()).hexdigest()
arrays=dict(X=X,F=F,nodes=Q,labels=lab,fixed=fix,sourceVertexIDs=z['sourceVertexIDs'],sourceFaceIDs=z['sourceFaceIDs'])
for k,v in arrays.items():assert sha(v)==M['arrays'][k]['sha256'] and list(v.shape)==M['arrays'][k]['shape']
assert np.array_equal(Q[fix],X[fix]) and len(ids)==94 and len(fix)==1238 and not np.intersect1d(ids,fix).size
dx=Q[ids]-X[ids];print('EXACT SOURCE, delta max',N(dx).max(),flush=True)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);fids=np.flatnonzero(np.isin(F,ids).any(1));eids=np.flatnonzero(np.isin(E,ids).any(1));f=F[fids];e=E[eids];Fi=F[:,0];flab=lab[Fi];groups=np.unique(lab[ids]);adj={}
for i,j in E:
 adj.setdefault(int(i),set()).add(int(j));adj.setdefault(int(j),set()).add(int(i))
def ring(i,k):
 seen={int(i)};r=set(seen)
 for _ in range(k):r|=set().union(*(adj[x]for x in r))
 return np.array(sorted(r-seen),int)
rings={k:[ring(i,k)for i in ids] for k in (1,2)}
P0=J(W0/'stock-poses/receipt.json');source=J(P('recovery1228-1100/work/extension8/stock-source/receipt.json'));srcdir=P('recovery1228-1100/work/extension8/stock-source')
manifest=J(C/'manifest.json');posebones=J(W0/'expected-bones.json')
assert P0['allPassed'] and source['allPassed'] and len(source['source'])==17
mod=P('user-review-1222/2230/original-guards');ns={};g=mod/'linear_swept_separation.py';exec(compile(g.read_text().replace('from rtree.index import Index,Property',''),str(g),'exec'),ns);cert=ns['certify_batch'];EPS=ns['EPS'];ns2={};g=mod/'linear_shared_feature.py';exec(compile(g.read_text(),str(g),'exec'),ns2);shared=ns2['certify_shared'];exe=P('recovery1530/work/cross_bvh')
def bbox(A,B,pad):
 lo=np.ascontiguousarray(np.c_[A.min(1),A.max(1)],dtype='<f8');hi=np.ascontiguousarray(np.c_[B.min(1),B.max(1)],dtype='<f8')
 raw=subprocess.run([str(exe)],input=struct.pack('<IId',len(A),len(B),pad)+lo.tobytes()+hi.tobytes(),stdout=subprocess.PIPE,check=True).stdout
 return np.frombuffer(raw,dtype='<u4').reshape(-1,2).astype(int)
def screen(A,B,pp):
 # screen fixed candidate pairs using exact indexed triangles.
 out=set();unknown=set()
 for k in range(0,len(pp),4096):
  ij=pp[k:k+4096];i,j=ij.T;bad,_=cert(A[i],A[i],B[j],B[j],max_depth=0)
  for i,j in ij[list(bad)]:
   t=(int(i),int(j))
   if vtk.vtkTriangle.TrianglesIntersect(*A[i].tolist(),*B[j].tolist()):out.add(t)
   else:unknown.add(t)
 return out,unknown
def stat(a,b):
 return dict(before=len(a[0]),after=len(b[0]),new=len(b[0]-a[0]),removed=len(a[0]-b[0]),unknownBefore=len(a[1]),unknownAfter=len(b[1]),unknownNew=len(b[1]-a[1]),unknownRemoved=len(a[1]-b[1]),newPairs=[list(t)for t in sorted(b[0]-a[0])[:50]],newUnknownPairs=[list(t)for t in sorted(b[1]-a[1])[:50]])
def getDelta(y,ang):
 B=Rotation.from_quat(posebones[ang]['humerus']['q'])
 # Rest-frame target is raw original; local polar/affine source->exact posed fit.
 out={'humerus-rigid':B.apply(dx)}
 checks={}
 for k in (1,2):
  pol=[];aff=[];vals=[]
  for i,ix,d in zip(ids,rings[k],dx):
   U=X[ix]-X[i];V=y[ix]-y[i];w=1/np.maximum(N(U),.1)
   L,_,rank,_=np.linalg.lstsq(U*w[:,None],V*w[:,None],rcond=1e-10)
   u,sv,vt=np.linalg.svd(L);R=u@vt
   if np.linalg.det(R)<0:u[:,-1]*=-1;R=u@vt
   pol.append(d@R);aff.append(d@(u@np.diag(np.clip(sv,.7,1.4))@vt));vals.append([int(rank),*sv.tolist(),float(np.linalg.det(L))])
  out[f'polar{k}']=np.array(pol);out[f'affine{k}']=np.array(aff);checks[str(k)]=vals
 return out,checks
area=lambda v,q:N(np.cross(v[q[:,1]]-v[q[:,0]],v[q[:,2]]-v[q[:,0]]))
normals=lambda v,q:np.cross(v[q[:,1]]-v[q[:,0]],v[q[:,2]]-v[q[:,0]])
length=lambda v,q:N(v[q[:,1]]-v[q[:,0]])
srcA=area(X,f);srcE=length(X,e);assert (srcA>0).all()and(srcE>0).all()
vol=lambda v,g:float(np.einsum('ij,ij->i',v[g[:,0]],np.cross(v[g[:,1]],v[g[:,2]])).sum()/6)
srcV={str(k):vol(X,F[flab==k])for k in groups}
def deviations(r):return np.maximum(np.maximum(.5-r,r-2),0)
def summary(x):return [float(x.min()),float(x.max()),int(((x<.5)|(x>2)).sum())]
out=dict(scope=__doc__,sourceSHA=H(D0),localSHA=H(D1),fixed=len(fix),changed=len(ids),affectedFaces=len(fids),affectedEdges=len(eids),rows=[],releaseReady=False)
def save():(W/'transport-native2300.json').write_text(json.dumps(out,indent=2))
for row in manifest['rows']:
 ang=str(row['angle']);p=next(x for x in P0['poses']if x['angle']==row['angle']);assert p['meta']['bones']==posebones[ang]
 for t in ['lat','trap']:
  for key,k2 in [('v','vSHA'),('f','fSHA')]:assert H(C/row[t][key])==row[t][k2]
 assert np.array_equal(F,np.fromfile(C/row['lat']['f'],'<u4').reshape(-1,3))
 original=np.fromfile(C/row['lat']['v'],'<f4').reshape(-1,3);Y=original.astype(float)/s
 ds,check=getDelta(Y,ang);maxDelta=max(float(N(t).max())for t in ds.values());pad=2*maxDelta+1e-4
 fa=Y[F];Af=Y[f]
 # Cache one full AABB candidate set per pose, conservative for every trial.
 pp=bbox(Af,fa,pad);ij=np.c_[fids[pp[:,0]],pp[:,1]];keep=(ij[:,0]!=ij[:,1]);pp=pp[keep];ij=ij[keep];pair=np.sort(ij,axis=1);_,ix=np.unique(pair,axis=0,return_index=True);pp=pp[ix];ij=ij[ix]
 same=F[ij[:,0],:,None]==F[ij[:,1],None,:];share=same.sum((1,2));local=pp[share==0];shrows={}
 for k in [1,2]:
  h=ij[share==k];S=[];A=[];B=[];h2=[]
  for i,j in h:
   common=np.intersect1d(F[i],F[j]);assert len(common)==k;S.append(common);A.append(np.setdiff1d(F[i],common));B.append(np.setdiff1d(F[j],common));h2.append((int(i),int(j)))
  shrows[k]=(np.stack(S),np.stack(A),np.stack(B),h2)
 def shscreen(v):
  ans=set()
  for k,(S,A,B,pairs)in shrows.items():
   bad,_=shared(v,v,S,A,B,max_depth=0);ans|={pairs[j]for j in bad}
  return ans
 self0=screen(Af,fa,local);sh0=shscreen(Y)
 opponents=[]
 for sr in source['source']:
  id=sr['id']
  if id=='v59Lat':continue
  if id=='v59TrapUpper':
   V=np.fromfile(C/row['trap']['v'],'<f4').reshape(-1,3).astype(float)/s;G=np.fromfile(C/row['trap']['f'],'<u4').reshape(-1,3)
  else:
   v0=W0/'stock-poses'/p['files'][id]['name'];p1=srcdir/sr['files']['faces']['name'];assert H(v0)==p['files'][id]['sha']and H(p1)==sr['files']['faces']['sha'];V=np.fromfile(v0,'<f4').reshape(-1,3).astype(float)/s;G=np.fromfile(p1,'<u4').reshape(-1,3)
  B=V[G];pairs=bbox(Af,B,pad);opponents.append((id,B,pairs,screen(Af,B,pairs)))
 # All candidate changed faces/vertices retained. Sample vertex + edge midpoint + centroid.
 def samples(v):return np.r_[v[ids],v[e].mean(1),v[f].mean(1)]
 Yp=samples(Y);lo=Yp.min(0)-maxDelta;hi=Yp.max(0)+maxDelta
 bns=all_bones(lo,hi)
 for k in posebones[ang]:
  b=bns[k];x=posebones[ang][k];b.r=Rotation.from_quat(x['q']);b.a=np.array(x['rest'])/s;b.p=np.array(x['p'])/s
 refs={k:np.maximum(-b.signed(b.inverse(Yp)),0)for k,b in bns.items()}
 YA=area(Y,f);YE=length(Y,e);Yn=normals(Y,f);YV={str(k):vol(Y,F[flab==k])for k in groups};base=dict(angle=ang,nativeLatSHA=row['lat']['vSHA'],nativeTrapSHA=row['trap']['vSHA'],maxProposalMm=maxDelta,broadPadMm=pad,sourcePoseBoneMatch=True,facePairs=len(local),sharedPairs={str(k):len(v[0])for k,v in shrows.items()},musclePairs={id:len(pp)for id,_,pp,_ in opponents},baselineSelf=[len(self0[0]),len(self0[1])],baselineSharedUnknown=len(sh0),baselineMutual={id:[len(x[0]),len(x[1])]for id,_,_,x in opponents},baselineArea=summary(YA/srcA),baselineEdge=summary(YE/srcE),baselineVolumes={k:YV[k]/srcV[k]for k in srcV},rigFit=check,bones=list(refs),rows=[])
 out['rows'].append(base);save();print('POSE',ang,'PAIRS',len(local),len(sh0),'MUTUAL',sum(len(x[3][0])for x in opponents), 'BONES',len(bns),flush=True)
 for method,d in ds.items():
  for scale in [.25,.5,.75,1.]:
   q=original.copy();q[ids]=((Y[ids]+d*scale)*s).astype('<f4');v=q.astype(float)/s
   assert np.array_equal(q[fix],original[fix]) and np.array_equal(q[np.setdiff1d(np.arange(len(X)),ids)],original[np.setdiff1d(np.arange(len(X)),ids)])
   ar=area(v,f)/srcA;er=length(v,e)/srcE;norm=normals(v,f);cos=(norm*Yn).sum(1)/(N(norm)*N(Yn))
   ap=deviations(ar)-deviations(YA/srcA);ep=deviations(er)-deviations(YE/srcE)
   vo={str(k):vol(v,F[flab==k])for k in groups};vs={k:vo[k]/YV[k]for k in vo}
   bone={};vp=samples(v)
   for k,b in bns.items():
    after=np.maximum(-b.signed(b.inverse(vp)),0);ref=refs[k];dif=after-ref
    bone[k]=dict(maxWorseMm=float(dif.max(initial=0)),worsePoints=int((dif>.1).sum()),maxBefore=float(ref.max(initial=0)),maxAfter=float(after.max(initial=0)),improvedPoints=int((dif<-.1).sum()))
   sa=screen(v[f],v[F],local);srow=stat(self0,sa);sh=shscreen(v);mu={id:stat(ref,screen(v[f],B,pp))for id,B,pp,ref in opponents}
   shape=dict(area=summary(ar),edge=summary(er),areaWorse=int((ap>1e-7).sum()),edgeWorse=int((ep>1e-7).sum()),negativeOrientation=int((cos<=0).sum()),minCos=float(cos.min()),componentVolumeVsPose=vs,componentVolumeVsSource={k:vo[k]/srcV[k]for k in vo})
   r=dict(method=method,scale=scale,shape=shape,bones=bone,self=srow,sharedNewUnknown=len(sh-sh0),sharedRemovedUnknown=len(sh0-sh),mutual=mu,newMutual=sum(x['new']for x in mu.values()),removedMutual=sum(x['removed']for x in mu.values()),unknownMutualNew=sum(x['unknownNew']for x in mu.values()),maxMovedMm=float(N(v-Y).max()),arraySHA=sha(q))
   r['relativeNonworse']=shape['areaWorse']==shape['edgeWorse']==shape['negativeOrientation']==0 and all(.95<=x<=1.05 for x in vs.values())and all(b['maxWorseMm']<=.1 for b in bone.values())and srow['new']==srow['unknownNew']==r['sharedNewUnknown']==r['newMutual']==r['unknownMutualNew']==0
   # Even relative pass is research only, because pre-existing issues remain.
   if r['relativeNonworse']:
    name=f'diagnostic-{ang}-{method}-{scale}.f32';q.tofile(W/name);r['diagnosticFile']=name
   base['rows'].append(r);save();print('CASE',ang,method,scale,'shape',shape['areaWorse'],shape['edgeWorse'],shape['negativeOrientation'],'bone',round(max(b['maxWorseMm']for b in bone.values()),5),'self',srow['new'],srow['removed'],r['sharedNewUnknown'],'mutual',r['newMutual'],r['removedMutual'],r['unknownMutualNew'],'PASS',r['relativeNonworse'],flush=True)
 out['complete']=len(out['rows'])==3 and all(len(x['rows'])==20 for x in out['rows']);save()
print('DONE',out.get('complete'),flush=True)
