"""Research diagnostic: pose-specific derivative of actual source-relative area/edge constraints; use small, linearly screened steps on the exact 94 free vertices. All final candidates rechecked on exact float32 native pose against local self/shared, bones and every other muscle. Static only; no release."""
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
def save():(W/'pose-common-strict2300.json').write_text(json.dumps(out,indent=2))
def prepare(row):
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

 from scipy.optimize import linprog
 from scipy.sparse import csr_matrix
 loc={int(v):j for j,v in enumerate(ids)};nv=len(ids)*3
 def linear(v):
  tr=v[f];u=tr[:,1]-tr[:,0];w=tr[:,2]-tr[:,0];nn=np.cross(u,w);n=nn/N(nn)[:,None];g1=np.cross(w,n)/srcA[:,None];g2=np.cross(n,u)/srcA[:,None];g0=-g1-g2
  eg=v[e[:,1]]-v[e[:,0]];eg=eg/(N(eg)*srcE)[:,None]
  D=np.zeros((len(f)+len(e),nv));D2=D[len(f):]
  for p,g in enumerate([g0,g1,g2]):
   for j,i in enumerate(f[:,p]):
    if int(i)in loc:D[j,3*loc[int(i)]:3*loc[int(i)]+3]=g[j]
  for p,g in enumerate([-eg,eg]):
   for j,i in enumerate(e[:,p]):
    if int(i)in loc:D2[j,3*loc[int(i)]:3*loc[int(i)]+3]=g[j]
  r=np.r_[area(v,f)/srcA,length(v,e)/srcE]
  return r,D
 def measure(q,method,scale):
  v=q.astype(float)/s;assert np.array_equal(q[fix],original[fix])and np.array_equal(q[np.setdiff1d(np.arange(len(X)),ids)],original[np.setdiff1d(np.arange(len(X)),ids)])
  ar=area(v,f)/srcA;er=length(v,e)/srcE;nn=normals(v,f);cos=(nn*Yn).sum(1)/(N(nn)*N(Yn));ap=deviations(ar)-deviations(YA/srcA);ep=deviations(er)-deviations(YE/srcE)
  vo={str(k):vol(v,F[flab==k])for k in groups};vs={k:vo[k]/YV[k]for k in vo}
  shape=dict(area=summary(ar),edge=summary(er),areaWorse=int((ap>1e-7).sum()),edgeWorse=int((ep>1e-7).sum()),areaImproved=int((ap<-1e-7).sum()),edgeImproved=int((ep<-1e-7).sum()),areaTotalExcess=float(deviations(ar).sum()),edgeTotalExcess=float(deviations(er).sum()),areaMaxWorse=float(ap.max(initial=0)),edgeMaxWorse=float(ep.max(initial=0)),negativeOrientation=int((cos<=0).sum()),minCos=float(cos.min()),componentVolumeVsPose=vs,componentVolumeVsSource={k:vo[k]/srcV[k]for k in vo})
  r=dict(method=method,scale=scale,shape=shape,maxMovedMm=float(N(v-Y).max()),arraySHA=sha(q),relativeNonworse=False)
  if shape['areaWorse']or shape['edgeWorse']or shape['negativeOrientation']or not all(.95<=z<=1.05 for z in vs.values()):return r
  bone={};vp=samples(v)
  for k in posebones[ang]:
   b=bns[k];x=posebones[ang][k];b.r=Rotation.from_quat(x['q']);b.a=np.array(x['rest'])/s;b.p=np.array(x['p'])/s
  for k,b in bns.items():
   after=np.maximum(-b.signed(b.inverse(vp)),0);ref=refs[k];dif=after-ref
   bone[k]=dict(maxWorseMm=float(dif.max(initial=0)),worsePoints=int((dif>.1).sum()),maxBefore=float(ref.max(initial=0)),maxAfter=float(after.max(initial=0)),improvedPoints=int((dif<-.1).sum()))
  sa=screen(v[f],v[F],local);srow=stat(self0,sa);sh=shscreen(v);mu={id:stat(ref,screen(v[f],B,pp))for id,B,pp,ref in opponents}
  r.update(bones=bone,self=srow,sharedNewUnknown=len(sh-sh0),sharedRemovedUnknown=len(sh0-sh),mutual=mu,newMutual=sum(x['new']for x in mu.values()),removedMutual=sum(x['removed']for x in mu.values()),unknownMutualNew=sum(x['unknownNew']for x in mu.values()))
  r['relativeNonworse']=all(b['maxWorseMm']<=.1 for b in bone.values())and srow['new']==srow['unknownNew']==r['sharedNewUnknown']==r['newMutual']==r['unknownMutualNew']==0
  return r


 rb,D=linear(Y)
 base['baselineAreaExcess']=float(deviations(rb[:len(f)]).sum());base['baselineEdgeExcess']=float(deviations(rb[len(f):]).sum());base['sourceLocalViolations']=int((deviations(rb)>0).sum())
 # Same source-frame direction transported by actual local two-ring polar
 # rotation at each angle. No independent per-angle vertex correction.
 rotations=[]
 for i,ix in zip(ids,rings[2]):
  U=X[ix]-X[i];V=Y[ix]-Y[i];w=1/np.maximum(N(U),.1)
  L,_,rank,_=np.linalg.lstsq(U*w[:,None],V*w[:,None],rcond=1e-10)
  u,sv,vt=np.linalg.svd(L);R=u@vt
  if np.linalg.det(R)<0:u[:,-1]*=-1;R=u@vt
  assert np.linalg.det(R)>0.99999
  rotations.append(R)
 return dict(angle=ang,linear=linear,measure=measure,base=base,rotation=np.stack(rotations),original=original,Y=Y,rb=rb)
from scipy.optimize import linprog
contexts=[prepare(row) for row in manifest['rows']]
qs=[x['original'].copy()for x in contexts];used=set();priorScore=sum(x['base']['baselineAreaExcess']+x['base']['baselineEdgeExcess']for x in contexts);out['history']=[]
def generate(qs):
 p=[]
 vds=[x['linear'](q.astype(float)/s)for x,q in zip(contexts,qs)]
 for j,i in enumerate(ids):
  if i in used:continue
  AA=[];bb=[];kall=0
  for ctx,(rv,Dv) in zip(contexts,vds):
   rb=ctx['rb'];lo=np.minimum(.5,rb);hi=np.maximum(2,rb)
   gg=Dv[:,3*j:3*j+3]@ctx['rotation'][j].T;rows=np.flatnonzero(N(gg)>1e-12)
   if not len(rows):continue
   bad=rows[(rv[rows]>2+1e-7)|(rv[rows]<.5-1e-7)];kall+=len(bad);sign=np.where(rv[bad]>2,1.,-1.)
   AA.append(np.r_[np.c_[gg[rows],np.zeros(len(rows))],np.c_[-gg[rows],np.zeros(len(rows))],np.c_[sign[:,None]*gg[bad],np.ones(len(bad))]])
   bb.append(np.r_[np.maximum(0.,hi[rows]-rv[rows]),np.maximum(0.,rv[rows]-lo[rows]),np.zeros(len(bad))])
  if kall==0:continue
  res=linprog([0.,0.,0.,-1.],A_ub=np.concatenate(AA),b_ub=np.concatenate(bb),bounds=[(-.03,.03)]*3+[(0,None)],method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
  if res.success and res.x[3]>1e-5:p.append((float(res.x[3]),j,int(i),res.x[:3],kall))
 return sorted(p,reverse=True,key=lambda z:z[0])
for iteration in range(16):
 props=generate(qs);print('COMMON PROPOSAL',iteration,len(props),flush=True);hist=dict(index=iteration,proposals=len(props),tests=[]);out['history'].append(hist);save();accepted=False
 for margin,j,i,d,nBad in props[:30]:
  if i in used:continue
  for step in [1.,.5,.25,.125]:
   qqs=[];rrs=[]
   for ctx,q in zip(contexts,qs):
    qq=q.copy();v=q.astype(float)/s;dp=d@ctx['rotation'][j];qq[i]=((v[i]+step*dp)*s).astype('<f4');qqs.append(qq)
    rr=ctx['measure'](qq,'common-strict-source-direction',step);rr['angle']=ctx['angle'];rrs.append(rr)
    if not rr['relativeNonworse']:break
   hist['tests'].append(dict(vertex=i,scale=step,predictedMinImprovement=margin,incidentViolations=nBad,sourceDeltaMm=(d*step).tolist(),rows=rrs))
   sc=sum(r['shape']['areaTotalExcess']+r['shape']['edgeTotalExcess']for r in rrs)
   if len(rrs)==3 and all(r['relativeNonworse']for r in rrs) and sc<priorScore-1e-6:
    used.add(i);qs=qqs;priorScore=sc;accepted=True;hist['accepted']=hist['tests'][-1];print('COMMON ACCEPT',iteration,i,margin,step,sc,flush=True);save();break
  if accepted:break
 if not accepted:break
if used:
 for ctx,q in zip(contexts,qs):
  base=ctx['base'];r=ctx['measure'](q,'common-strict-final',1.);assert r['relativeNonworse'];name=f'pose-common-strict-{ctx["angle"]}-best.f32';q.tofile(W/name);base['best']=dict(r,changedIDs=sorted(used),file=name,fileSHA=H(W/name))
out['complete']=True;out['commonChangedIDs']=sorted(used);save();print('DONE',len(used),flush=True)
