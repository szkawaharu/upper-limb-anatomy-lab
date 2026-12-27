"""Actual native p90 80.5–82.5 sampled source-relative shape and
bone contact eventlock, first frozen legacy-mask geometry unchanged.
Moving three bones and valid near stationary atlas surfaces: sampled only,
not a continuous or whole-surface certificate."""
from pathlib import Path as P
import numpy as np,json,hashlib,sys
import p90_native_guard90
from transport_common1530 import *
from scipy.spatial.transform import Rotation
W=P('recovery1227-2000/work');D=P('recovery1227-1800/work/dynamic-p90-lat-state1800');rec=J(D/'lat-state.json');man=J(W/'2000-lat-stock-near815-samples.json')
def arr(p,sha,t,shape):
 assert H(p)==sha;return np.fromfile(p,t).reshape(shape)
X=arr(D/rec['files']['rest']['name'],rec['files']['rest']['SHA'],'<f4',(-1,3)).astype(float)/s;F=arr(D/rec['files']['faces']['name'],rec['files']['faces']['SHA'],'<u4',(-1,3)).astype(int);w=arr(D/rec['files']['weights']['name'],rec['files']['weights']['SHA'],'<f4',(-1,));fixed=(w==0)|(w==1);n=len(w);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);l=N(X[E[:,1]]-X[E[:,0]]);E=E[l>=.5];L=l[l>=.5];A0=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));assert A0.min()>0
def geom(q):return N(np.cross(q[F[:,1]]-q[F[:,0]],q[F[:,2]]-q[F[:,0]]))/A0,N(q[E[:,1]]-q[E[:,0]])/L
df=lambda z:np.maximum(.5-z,0)+np.maximum(z-2,0)
radius=1.;res=J(W/'2000-lat-sampled-window-shape-result.json')['results'][-1];assert res['radius']==radius and res['allSampledShapeNonworsening']
delta=arr(W/'2000-lat-window1.0-delta.f64',res['deltaSHA'],'<f8',(-1,3)).copy()/s
support=np.flatnonzero((delta!=0).any(1));affected=np.flatnonzero(np.isin(F,support).any(1));Sidx=np.r_[np.c_[support,support,support],F[affected]];Sb=np.r_[np.c_[np.ones(len(support)),np.zeros((len(support),2))],np.full((len(affected),3),1/3)]
sample=lambda v:(v[Sidx]*Sb[:,:,None]).sum(1)
src=sample(X);stock={};lo=src.min(0);hi=src.max(0)
for r in man['rows']:
 e=r['angle']
 if not 80.5<=e<=82.5:continue
 q=arr(W/r['file'],r['sha'],'<f4',(-1,3)).astype(float)/s;a0,b0=geom(q);p=sample(q);lo=np.minimum(lo,p.min(0)-1);hi=np.maximum(hi,p.max(0)+1);stock[e]=(q,a0,b0,p,poses(round(e*32),True))
bones=a.bones.copy();skipped=[];stationary=[]
for r in broad.manifest:
 if r['group'] not in ['ribs','sternum','cartilage','spine','discs']:continue
 p=broad.ROOT/'__trusted_atlas'/r['file'];b=p.read_bytes();assert len(b)==r['bytes']and hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()==r['sha'];V,T=broad.raw(p)
 if broad.disjoint(lo,hi,V.min(0),V.max(0)):continue
 ed=np.sort(T[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,cnt=np.unique(ed,axis=0,return_counts=True);vol=float(np.einsum('ij,ij->i',V[T[:,0]],np.cross(V[T[:,1]],V[T[:,2]])).sum()/6)
 if not(cnt==2).all()or vol<=0:skipped.append(r['id']);continue
 bones[r['id']]=broad.StaticBone(r['id'],V,T);stationary.append(r['id'])
print('bones',list(bones),'skipped',skipped,'sample points',len(Sidx),flush=True)
def query(b,x):
 d=N(np.maximum(np.maximum(b.lo-x,x-b.hi),0));m=np.flatnonzero(d==0)
 if len(m):d[m]=b.signed(x[m])
 return np.maximum(-d,0)
def transform(p,e,k):
 if k not in ['humerus','scapula','clavicle']:return p
 R,P0,S,_=stock[e][4];return R[k].inv().apply(p-P0[k])+S[k]
srcD={k:query(b,src)for k,b in bones.items()};baseD={}
for e,(_,_,_,p,_) in stock.items():baseD[e]={k:query(b,transform(p,e,k))-srcD[k]for k,b in bones.items()}
print('baseline sampled distances ready',flush=True)
def bump(e):
 t=min(1,abs(e-81.5)/radius);return 1-t**3*(10-15*t+6*t*t)
def checked(e,d):
 q,a,b,p,_=stock[e];y=((q+bump(e)*d)*s).astype('<f4').astype(float)/s;assert np.array_equal(y[fixed],q[fixed]);ar,er=geom(y);x,z=df(a),df(b);u,v=df(ar),df(er);fa=(a<.5)|(a>2);fb=(b<.5)|(b>2);aa=(ar<.5)|(ar>2);ee=(er<.5)|(er>2);badf=np.flatnonzero((u>x+1e-5)|(aa&~fa));bade=np.flatnonzero((v>z+1e-5)|(ee&~fb));rr=dict(angle=e,oldArea=int(fa.sum()),newArea=int(aa.sum()),oldEdge=int(fb.sum()),newEdge=int(ee.sum()),badArea=len(badf),badEdge=len(bade),changed=int((y!=q).any(1).sum()),boneBad=0,bone={});locks=[F[badf].ravel(),E[bade].ravel()]
 if rr['changed']:
  yy=sample(y)
  for k,bone in bones.items():
   bd=baseD[e][k];ad=query(bone,transform(yy,e,k))-srcD[k];bad=np.flatnonzero(ad>np.maximum(.1,bd)+1e-6);rr['boneBad']+=len(bad)
   rr['bone'][k]=dict(beforeDeficit=float(np.maximum(bd-.1,0).sum()),afterDeficit=float(np.maximum(ad-.1,0).sum()),new=int(((ad>.1)&(bd<=.1)).sum()),worse=len(bad))
   if len(bad):locks.append(Sidx[bad].ravel())
 return y,np.unique(np.concatenate(locks)),rr
history=[]
for it in range(12):
 rows=[];locks=[]
 for e in sorted(stock):
  y,l,r=checked(e,delta);rows.append(r);locks.append(l)
 ix=np.unique(np.concatenate(locks));ix=ix[(delta[ix]!=0).any(1)];history.append(dict(it=it,locked=len(ix),retained=int((delta!=0).any(1).sum()),badArea=sum(x['badArea']for x in rows),badEdge=sum(x['badEdge']for x in rows),boneBad=sum(x['boneBad']for x in rows)));print(history[-1],flush=True)
 if not len(ix):break
 delta[ix]=0
rows=[];hashes={}
for e in sorted(stock):
 y,_,r=checked(e,delta);rows.append(r);b=(y*s).astype('<f4').tobytes();fn=f'2000-lat-window-bone-{e}.f32';(W/fn).write_bytes(b);hashes[str(e)]={'file':fn,'sha':hashlib.sha256(b).hexdigest()}
b=(delta*s).astype('<f8').tobytes();(W/'2000-lat-window-bone-delta.f64').write_bytes(b);cen=next(r for r in rows if r['angle']==81.5)
out=dict(scope=__doc__,radius=radius,interval=[min(stock),max(stock)],sampleCount=len(stock),candidateDeltaSHA=hashlib.sha256(b).hexdigest(),testedBones=list(bones),invalidNearBones=skipped,sourceSampleCount=len(Sidx),center=cen,rows=rows,poseAssets=hashes,history=history,allSampledNonworsening=all(not(x['badArea']or x['badEdge']or x['boneBad'])for x in rows),releaseReady=False)
(W/'2000-lat-sampled-window-bone-result.json').write_text(json.dumps(out,indent=2));print('COMPLETE',out['allSampledNonworsening'],cen,flush=True)
