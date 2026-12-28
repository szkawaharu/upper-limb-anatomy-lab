"""Original stock deltoid source/pose audit. Exact archived source and pose
arrays only, no change of anatomical attachment, no clinical claim. Static
source-relative numerical diagnostics; pair intersections are not all harmful."""
from pathlib import Path as P
import sys,json,hashlib,struct,subprocess,collections
import numpy as np
sys.path.insert(0,'recovery1228-1200')
from neutral_context1200 import *
W=P('recovery1228-2330');S=P('recovery1228-1100/work/extension8/stock-source');P0=P('recovery1228-2230/stock-poses');C=P('recovery1228-2230/native-payload')
source=J(S/'receipt.json');poses=J(P0/'receipt.json');nat=J(C/'manifest.json');old=J(P('restore-1228-0000/stocksummary.json'));assert source['allPassed']and poses['allPassed']
ids=['v60DeltMid','v60DeltPost','v60DeltAnt'];sr={x['id']:x for x in source['source']}
def file(id,key):
 f=S/sr[id]['files'][key]['name'];assert H(f)==sr[id]['files'][key]['sha'];return f
def rest(id):return np.fromfile(file(id,'rest'),'<f4').reshape(-1,3).astype(float)/s
def faces(id):return np.fromfile(file(id,'faces'),'<u4').reshape(-1,3)
def posed(id,ang,includeNative=False):
 if includeNative and ang in (50,55) and id in ('v59Lat','v59TrapUpper'):
  kind='lat'if id=='v59Lat'else'trap';rr=next(x for x in nat['rows']if x['angle']==ang)[kind];f=C/rr['v'];ff=C/rr['f'];assert H(f)==rr['vSHA']and H(ff)==rr['fSHA'];return np.fromfile(f,'<f4').reshape(-1,3).astype(float)/s,np.fromfile(ff,'<u4').reshape(-1,3)
 if ang==90:f=file(id,'positions')
 else:
  rr=next(x for x in poses['poses']if x['angle']==ang)['files'][id];f=P0/rr['name'];assert H(f)==rr['sha']
 return np.fromfile(f,'<f4').reshape(-1,3).astype(float)/s,faces(id)
def rig(ang):return next(x for x in old['poses']if x['angle']==0)['bones'] if ang==0 else sr[ids[0]]['bones'] if ang==90 else next(x for x in poses['poses']if x['angle']==ang)['meta']['bones']
mod=P('user-review-1222/2230/original-guards');ns={};g=mod/'linear_swept_separation.py';exec(compile(g.read_text().replace('from rtree.index import Index,Property',''),str(g),'exec'),ns);cert=ns['certify_batch'];EPS=ns['EPS'];exe=P('recovery1530/work/cross_bvh')
def broad(A,B,pad=EPS):
 a=np.ascontiguousarray(np.c_[A.min(1),A.max(1)],dtype='<f8');b=np.ascontiguousarray(np.c_[B.min(1),B.max(1)],dtype='<f8')
 raw=subprocess.run([str(exe)],input=struct.pack('<IId',len(A),len(B),pad)+a.tobytes()+b.tobytes(),stdout=subprocess.PIPE,check=True).stdout;return np.frombuffer(raw,dtype='<u4').reshape(-1,2).astype(int)
def screen(A,B,pp):
 hit=set();unk=set()
 for k in range(0,len(pp),4096):
  ij=pp[k:k+4096];i,j=ij.T;bad,_=cert(A[i],A[i],B[j],B[j],max_depth=0)
  for i,j in ij[list(bad)]:
   x=(int(i),int(j))
   if vtk.vtkTriangle.TrianglesIntersect(*A[i].tolist(),*B[j].tolist()):hit.add(x)
   else:unk.add(x)
 return hit,unk
def selfscreen(v,F):
 T=v[F];p=broad(T,T);p=p[p[:,0]<p[:,1]];q=(F[p[:,0],:,None]==F[p[:,1],None,:]).any((1,2));return screen(T,T,p[~q])
def hits(a,b):return screen(a,b,broad(a,b))
def descr(r):
 bad=(r<.5)|(r>2);return dict(min=float(r.min(initial=np.inf)),max=float(r.max(initial=0)),bad=int(bad.sum()),small=int((r<.5).sum()),large=int((r>2).sum()))
def area(V,F):return N(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]))
def edge(V,E):return N(V[E[:,1]]-V[E[:,0]])
out=dict(scope=__doc__,anatomicalReference='https://www.ncbi.nlm.nih.gov/books/NBK537056/',rows=[],mutual=[],releaseReady=False)
def save():(W/'deltoid-original-audit2330.json').write_text(json.dumps(out,indent=2))
contour=J(P('recovery1228-2300/visible-contour-attribution2300.json'))
for id in ids:
 X=rest(id);F=faces(id);weights=np.fromfile(file(id,'weights'),'<f4');lane=np.fromfile(file(id,'lane'),'<f4');mat=np.fromfile(file(id,'material'),'<f4');assert len(weights)==len(X)
 E,cnt=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),return_counts=True,axis=0);print(id,'verts',len(X),'faces',len(F),'boundary',int((cnt==1).sum()),'nonmanifold',int((cnt>2).sum()),'pins',sum(weights==0),sum(weights==1),flush=True)
 A=area(X,F);L=edge(X,E);assert np.all(A>0)and np.all(L>0)
 bns=all_bones(X.min(0)-4,X.max(0)+4);print('bones',list(bns),flush=True)
 # Source distances are rest-frame bone signed distance, no alignment shift.
 # Model's exact origin pins are weight=0; insertion=1 model pins.
 origin=np.flatnonzero(weights==0);insertion=np.flatnonzero(weights==1);ob='clavicle'if id=='v60DeltAnt'else 'scapula'
 ref={k:np.maximum(-b.signed(X),0)for k,b in bns.items()}
 originDis=abs(bns[ob].signed(X[origin]));insDis=abs(bns['humerus'].signed(X[insertion])) if len(insertion)else np.array([])
 def dis(r):return {'maxMm':float(r.max(initial=0)),'over2':int((r>2).sum()),'over5':int((r>5).sum()),'over10':int((r>10).sum())}
 rr=dict(id=id,vertices=len(X),faces=len(F),boundaryEdges=int((cnt==1).sum()),nonmanifoldEdges=int((cnt>2).sum()),originPins=len(origin),insertionPins=len(insertion),weightMin=float(weights.min()),weightMax=float(weights.max()),originBone=ob,originPinDistance=dis(originDis),insertionPinDistance=dis(insDis),angles=[])
 out['rows'].append(rr);save()
 baseHits=None
 for ang in [0,50,55,90]:
  Y,F2=posed(id,ang);assert np.array_equal(F,F2)
  ar=area(Y,F)/A;er=edge(Y,E)/L;bad=(ar<.5)|(ar>2);badE=(er<.5)|(er>2);badF=np.flatnonzero(bad)
  # Pose comparison in actual rotated reference frame for exact pins.
  b=rig(ang);obv=b[ob];R0=Rotation.from_quat(obv['q']);pinTarget=R0.apply(X[origin]-np.array(obv['rest'])/s)+np.array(obv['p'])/s
  pinerr=N(Y[origin]-pinTarget)
  b2=b['humerus'];R1=Rotation.from_quat(b2['q']);pinTarget=R1.apply(X[insertion]-np.array(b2['rest'])/s)+np.array(b2['p'])/s;pinerr1=N(Y[insertion]-pinTarget)
  bon={}
  for k,bb in bns.items():
   if k in b:
    q=b[k];bb.r=Rotation.from_quat(q['q']);bb.a=np.array(q['rest'])/s;bb.p=np.array(q['p'])/s
   depth=np.maximum(-bb.signed(bb.inverse(Y)),0);inc=depth-ref[k];bon[k]=dict(maxMm=float(depth.max(initial=0)),penetrationGT01=int((depth>.1).sum()),maxIncreaseMm=float(inc.max(initial=0)),increaseGT01=int((inc>.1).sum()))
  h,u=selfscreen(Y,F)
  if baseHits is None:baseHits=(h,u)
  hit0,unk0=baseHits
  # Actual rendered sample faces from prior posterior-close screenshot where available.
  cr=next((x for x in contour['rows']if x['angle']==ang),None);vf=[] if cr is None else sorted(set(t['hit']['face']for t in cr['samples']if t['hit']and t['hit']['id']==id))
  weightBins=[int(((weights[F[badF]].mean(1)>=lo)&(weights[F[badF]].mean(1)<hi)).sum())for lo,hi in [(0,.2),(.2,.4),(.4,.6),(.6,.8),(.8,1.0001)]]
  row=dict(angle=ang,area=descr(ar),edge=descr(er),originPinMaxTransformErrorMm=float(pinerr.max(initial=0)),insertionPinMaxTransformErrorMm=float(pinerr1.max(initial=0)),badAreaWeights=weightBins,badAreaWithExactPin=int(np.isin(F[badF],np.r_[origin,insertion]).any(1).sum()),selfCount=len(h),selfUnknown=len(u),newSelf=len(h-hit0),newSelfUnknown=len(u-unk0),visibleSampleFaces=len(vf),visibleAreaBad=int(bad[vf].sum())if vf else 0,bones=bon,topAreaFaces=[{'face':int(i),'ratio':float(ar[i]),'weights':weights[F[i]].tolist(),'centerMm':Y[F[i]].mean(0).tolist()}for i in np.argsort(np.maximum(ar,1/ar))[-10:][::-1]])
  rr['angles'].append(row);save();print(id,ang,'area',row['area']['bad'],'edge',row['edge']['bad'],'newself',row['newSelf'],'bone',[(k,v['maxIncreaseMm'],v['increaseGT01'])for k,v in bon.items()if v['increaseGT01']],'pindist',rr['originPinDistance'],flush=True)
pairs=[('v60DeltMid','v60DeltPost'),('v60DeltMid','v60DeltAnt'),('v60DeltPost','v60DeltAnt'),('v60DeltMid','v59TrapUpper'),('v60DeltPost','v59TrapMiddle'),('v60DeltPost','v59Lat'),('v60DeltMid','v59Lat')]
for a,b in pairs:
 base=None
 for ang in [0,50,55,90]:
  A,F=posed(a,ang);B,G=posed(b,ang);h,u=hits(A[F],B[G])
  if base is None:base=(h,u)
  h0,u0=base
  row=dict(a=a,b=b,angle=ang,intersections=len(h),unknown=len(u),newSinceZero=len(h-h0),removedSinceZero=len(h0-h),newUnknownSinceZero=len(u-u0),sourceRelative=True,stock=True)
  if ang in [50,55] and b in ['v59TrapUpper','v59Lat']:
   V,G2=posed(b,ang,True);nh,nu=hits(A[F],V[G2]);row['nativeOpponent']={'hit':len(nh),'unknown':len(nu),'note':'different topology; counts not pair-diff'}
  out['mutual'].append(row);save();print('MUTUAL',a,b,ang,row['intersections'],row['newSinceZero'],row['unknown'],row.get('nativeOpponent'),flush=True)
out['complete']=True;save();print('DONE',flush=True)
