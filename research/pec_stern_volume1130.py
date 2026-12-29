"""Trace exact source pectoralis material transport at reported visible loss.
Compare original field with unmodified weight rigid interpolation; no clinical attachment assumptions."""
from pathlib import Path as P
import json,hashlib,numpy as np,collections
from scipy.spatial.transform import Rotation
D=P('/tmp/v077-1030/gap');Q=P('/tmp/v077-1030/ray')
O=P('/tmp/v077-1130/stern-volume');O.mkdir(parents=True,exist_ok=True)
r=json.load(open(D/'receipt.json'));ray=json.load(open(Q/'rays.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90');s=.00555
def H(b):return hashlib.sha256(b).hexdigest()
def read(d,dt):b=(D/d['path']).read_bytes();assert H(b)==d['sha'];return np.frombuffer(b,dt).copy()
def qmul(a,b):
 a=np.asarray(a);b=np.asarray(b);v=np.cross(a[...,:3],b[...,:3])+a[...,:3]*b[...,3,None]+b[...,:3]*a[...,3,None];w=a[...,3]*b[...,3]-(a[...,:3]*b[...,:3]).sum(-1)
 return np.concatenate((v,w[...,None]),axis=-1)
def dq(a):
 q=np.array(a['q'],float);p=np.array(a['p'],float)/s-Rotation.from_quat(q).apply(np.array(a['rest'])/s)
 return q,.5*qmul(np.r_[p,0.],q)
def dqs(V,w,a,b):
 qa,da=dq(a);qb,db=dq(b)
 if qa@qb<0:qb=-qb;db=-db
 q=(1-w[:,None])*qa+w[:,None]*qb;d=(1-w[:,None])*da+w[:,None]*db;n=np.linalg.norm(q,axis=1);q/=n[:,None];d/=n[:,None];c=q.copy();c[:,:3]*=-1
 return Rotation.from_quat(q).apply(V)+2*qmul(d,c)[:,:3]
def rigid(V,a):return Rotation.from_quat(a['q']).apply(V-np.array(a['rest'])/s)+np.array(a['p'])/s
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}

from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
orig=np.load('/tmp/v077-1030/pec/v60PecStern/source-raw-and-lift.npz');derived=np.load('/tmp/v077-1130/stern-rest-constrained/derived-stern-constrained.npz')
major=derived['majorIndices'];F=derived['majorFaces'];V=derived['candidateMm'][major];V0=orig['positionsMm'][major];w=orig['weights'][major];fixed0=orig['rawFixed0'][major];fixed1=orig['rawFixed1'][major];fixed=fixed0|fixed1;assert fixed0.any()and fixed1.any()
qA=identity;qB=fr['prep']['bones']['humerus']
target={'stockLift':orig['diagnosticLiftMm'][major]+(V-V0),'linear':(1-w[:,None])*rigid(V,qA)+w[:,None]*rigid(V,qB),'dqs1':dqs(V,w,qA,qB),'dqs2':dqs(V,w*w,qA,qB),'dqs3':dqs(V,w*w*w,qA,qB)}
for k in ['dist1','dist1soft2','dist2soft1','dist2soft1p5']:
 z=np.load('/tmp/v077-1100/flow/v60PecStern-raw-'+k+'.npz');assert np.array_equal(z['faces'],orig['faces']);target['oldflow-'+k]=z['positionsMm'][major]+(V-V0)
for key,x in target.items():x[fixed0]=V[fixed0];x[fixed1]=rigid(V[fixed1],qB)
print('STERN_ORIGINAL_FIXED',len(V),int(fixed.sum()),float(w.min()),float(np.max(np.linalg.norm(V-V0,axis=1))),flush=True)
norm=lambda x:np.linalg.norm(x,axis=-1)
def volume(W,T):return np.linalg.det(np.stack([W[T[:,i]]-W[T[:,0]]for i in (1,2,3)],axis=2))
def volstats(j,w):
 neg=j<=0;out=(j<.5)|(j>2);return {'nonpositive':int(neg.sum()),'minJ':float(j.min()),'maxJ':float(j.max()),'bandOut':int(out.sum()),'negativeRestVolumeFrac':float(w[neg].sum()/w.sum()),'bandOutRestVolumeFrac':float(w[out].sum()/w.sum()),'totalVolumeRatio':float(w@j/w.sum())}
def shape(X):
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 area=lambda Y:norm(np.cross(Y[F[:,1]]-Y[F[:,0]],Y[F[:,2]]-Y[F[:,0]]))
 ar=area(X)/area(V);er=norm(X[E[:,1]]-X[E[:,0]])/norm(V[E[:,1]]-V[E[:,0]])
 return {'areaBad':int(((ar<.5)|(ar>2)).sum()),'edgeBad':int(((er<.5)|(er>2)).sum())}
rows=[]
for kind in ['plain','quality']:
 file=P('/tmp/v077-1130/stern-tets/v60PecStern')/(kind+'-exact-tets.npz');q=np.load(file);W=q['nodesMm'];T=q['elements'];I=q['boundaryIndices'];M=q['rawMajorIndices'];vol=q['restVolume'];assert np.array_equal(M,major) and np.array_equal(W[I],V) and np.all(vol>0)
 E=np.stack([W[T[:,i]]-W[T[:,0]]for i in (1,2,3)],axis=2);Inv=np.linalg.inv(E);B=np.concatenate([-Inv.sum(1)[:,None,:],Inv],axis=1);K0=vol[:,None,None]*np.einsum('tik,tjk->tij',B,B);rr=np.broadcast_to(T[:,:,None],K0.shape).reshape(-1);cc=np.broadcast_to(T[:,None,:],K0.shape).reshape(-1);K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
 interior=np.setdiff1d(np.arange(len(W)),I);Hf=splu(K[interior][:,interior].tocsc())if len(interior)else None
 wh=np.zeros(len(W));wh[I]=w
 if len(interior):wh[interior]=Hf.solve(-K[interior][:,I]@w)
 unclipped=[float(wh.min()),float(wh.max())];outlierCount=int(((wh<0)|(wh>1)).sum());wh=np.clip(wh,0,1);assert np.array_equal(wh[I],w)
 report={'kind':kind,'meshSHA':H(file.read_bytes()),'nodes':len(W),'elements':len(T),'interior':len(interior),'unclippedWeightRange':unclipped,'weightOutlierCount':outlierCount,'weightRange':[float(wh.min()),float(wh.max())],'fields':[]}
 for name,X in target.items():
  Y=W.copy();Y[I]=X
  if len(interior):Y[interior]=Hf.solve(-K[interior][:,I]@X)
  rr={'name':name,'harmonicPosition':volstats(volume(Y,T)/(6*vol),vol),'shape':shape(X),'pinExact':bool(np.array_equal(Y[I[fixed0]],V[fixed0]) and np.array_equal(Y[I[fixed1]],rigid(V[fixed1],qB)))}
  if name in ['linear','dqs1','dqs2','dqs3']:
   ww=wh if name in ['linear','dqs1']else wh**int(name[-1]);Z=(1-ww[:,None])*rigid(W,qA)+ww[:,None]*rigid(W,qB)if name=='linear'else dqs(W,ww,qA,qB);Z[I]=X
   rr['harmonicWeightField']=volstats(volume(Z,T)/(6*vol),vol)
  report['fields'].append(rr);print('STERN_VOLUME',kind,name,json.dumps(rr),flush=True)
 rows.append(report);(O/'receipt.json').write_text(json.dumps({'sourceDerivedRest':True,'oldFlowDerivedBoundaryApproximation':True,'releaseReady':False,'rows':rows},indent=2))
