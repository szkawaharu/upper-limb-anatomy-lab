"""Numerical conservative signed-depth surface bounds on decoded middle
trapezius at 105 degrees. Unlike the prior penetration-only bound,
positive exterior distance prunes fully outside descendants. A closest
boundary witness (and plane projection inside a single closed bone
triangle) bounds maximum penetration. Never treat finite samples or
floating-point signs as an exact global surface certificate."""
from pathlib import Path
import numpy as np,json,hashlib,time,sys
from scipy.spatial.transform import Rotation
s=Path('research/20261231-1630/adaptive-bone-surface1630.py').read_text().split("P=D/'middle-last-local-h2-1600-combined-lastdense1630-part'")[0]
exec(compile(s,'tight-bone-prep','exec'))
G=Path('../grid1700');G.mkdir(exist_ok=True)
name=sys.argv[1] if len(sys.argv)>1 else 'middle-last-local-h2-1600-combined-adaptive1630'
mode=sys.argv[2]if len(sys.argv)>2 else 'shoulder';P=D/(name+'-part');r=json.load(open(P/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
def rd(file,typ,sha):
 b=(P/file).read_bytes();assert H(b)==sha;return np.frombuffer(b,typ).reshape(-1,3)
X=rd('middle-source-mm.bin','<f8',r['sourceMmSHA']);Y=rd('middle-decoded.bin','<f8',r['decodedSHA'])/S;F=rd('middle-faces.bin','<u4',r['facesSHA']);parents=np.fromfile(P/'middle-parents.bin','<u4');assert H(parents.tobytes())==r['parentSHA'];out=[]
eps=1e-7;threshold=.1;cap=int(sys.argv[3])if len(sys.argv)>3 else 600000
def split(T):
 a,b,c=T.transpose(1,0,2);d=(a+b)/2;e=(b+c)/2;f=(c+a)/2
 return np.concatenate([np.stack([a,d,f],1),np.stack([d,b,e],1),np.stack([f,e,c],1),np.stack([d,e,f],1)])
def area(t):return np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)*.5
# Bound distance between all points in the triangle and a sample point.
def calc_bounds(T0,T1,V,Fb,M):
 # include 3 vertices + centroid. Shared coordinates cached within batch.
 A0=np.concatenate((T0,T0.mean(1)[:,None,:]),axis=1);A1=np.concatenate((T1,T1.mean(1)[:,None,:]),axis=1)
 def query(A):
  z=A.reshape(-1,3);u,inv=np.unique(z,axis=0,return_inverse=True)
  d=np.empty(len(u));f=np.empty(len(u),np.uint32);b=np.empty((len(u),3));flags=np.empty(len(u),np.int32)
  for ii in range(0,len(u),150000):
   j=slice(ii,ii+150000);d[j],f[j],b[j],flags[j],_=M.query(u[j],threads=4)
  return d[inv].reshape(A.shape[:2]),f[inv].reshape(A.shape[:2]),b[inv].reshape(A.shape),flags[inv].reshape(A.shape[:2]),len(u)
 ds,_,_,fs,n0=query(A0);dp,face,b,fp,n1=query(A1)
 badflag=((fs!=0)&(np.abs(ds)>1e-6))|((fp!=0)&(np.abs(dp)>1e-6))
 # flag4 near zero -> numerical surface distance uncertainty within 1e-6;
 # do not certify if any nonzero ambiguous signs outside that band.
 invalid=badflag.any(1); e=eps+np.where((fs!=0)|(fp!=0),1e-6,0)
 p0=np.maximum(-ds,0);p1=np.maximum(-dp,0);delta=p1-p0
 R0=np.linalg.norm(A0[:,:,None,:]-T0[:,None,:,:],axis=-1).max(2);R1=np.linalg.norm(A1[:,:,None,:]-T1[:,None,:,:],axis=-1).max(2)
 base=(delta+R0+R1+2*e).min(1)
 upper=np.maximum(-dp+R1+e,0).min(1);lower=np.maximum(-ds-R0-e,0).max(1)
 boundIndependent=upper-lower
 # A known point on the closed bone triangle is a valid upper bound on
 # unsigned distance to boundary, regardless of the winding sign.
 tri=V[Fb[face]];nearest=np.einsum('ntv,ntvj->ntj',b,tri)
 witness=np.linalg.norm(nearest[:,:,None,:]-T1[:,None,:,:],axis=-1).max(2).min(1)+eps
 # If every projected triangle vertex is inside the SAME bone triangle,
 # orthogonal projection is a convex affine map and plane distance upper
 # bounds unsigned distance over the entire child. Strict interior only.
 ab=tri[:,:,1]-tri[:,:,0];ac=tri[:,:,2]-tri[:,:,0];v=T1[:,None,:,:]-tri[:,:,0,None,:]
 c=np.cross(ab,ac);cn=np.linalg.norm(c,axis=2);valid=cn>1e-12;nn=c/np.maximum(cn[:,:,None],1e-30)
 plane=np.einsum('ntvj,ntj->ntv',v,nn);project=v-plane[:,:,:,None]*nn[:,:,None,:]
 aa=np.einsum('nti,nti->nt',ab,ab);bb=np.einsum('nti,nti->nt',ab,ac);cc=np.einsum('nti,nti->nt',ac,ac);de=aa*cc-bb*bb;valid&=de>1e-16
 u=np.einsum('ntvi,nti->ntv',project,ab);w=np.einsum('ntvi,nti->ntv',project,ac)
 uu=(cc[:,:,None]*u-bb[:,:,None]*w)/np.maximum(de[:,:,None],1e-30);vv=(aa[:,:,None]*w-bb[:,:,None]*u)/np.maximum(de[:,:,None],1e-30)
 valid&=((uu>1e-7)&(vv>1e-7)&(uu+vv<1-1e-7)).all(2)
 planeb=np.where(valid,np.abs(plane).max(2)+eps,np.inf).min(1)
 ub=np.minimum.reduce([base,boundIndependent,witness-lower,planeb-lower])
 ub=np.where(invalid,np.inf,ub)
 return ub,delta,invalid,n0+n1,dict(base=int((base<=threshold).sum()),independent=int((boundIndependent<=threshold).sum()),witness=int((witness-lower<=threshold).sum()),plane=int((planeb-lower<=threshold).sum()),combined=int((ub<=threshold).sum()),outside=int((upper<=eps).sum()))
boneList=['scapula','clavicle','humerus'] if mode=='shoulder' else ([mode] if mode in bones else ([k for k in bones if k not in ['scapula','clavicle','humerus']] if mode=='others' else list(bones)))
for bone in boneList:
 V,Fb=mesh(bones[bone]);lo=V.min(0);hi=V.max(0)
 rot=Rotation.from_quat(rig[bone]['q'])if bone in rig else Rotation.identity();p=np.array(rig[bone]['p'])/S if bone in rig else np.zeros(3);rest=np.array(rig[bone]['rest'])/S if bone in rig else np.zeros(3)
 Yb=rot.inv().apply(Y-p)+rest;Sx=X[F];Sy=Yb[F]
 broad=((Sy.min(1)<=hi+eps)&(Sy.max(1)>=lo-eps)).all(1);ids=np.flatnonzero(broad);outside=int((~broad).sum());totalArea=float(area(Sx).sum());T0=Sx[ids];T1=Sy[ids];pid=ids.copy();checked=0;resolved=outside;wits=[];hist=[];stop='empty';boneStart=time.time()
 if len(T0):
  with nd.Mesh(V,Fb) as M:
   for level in range(19):
    if not len(T0):break
    if len(T0)>cap or time.time()-boneStart>220:stop='budget';break
    keep=[];counters={k:0 for k in ['base','independent','witness','plane','combined','outside']};invalid=0;badHits=0;maxD=0;boundmax=0
    for j in range(0,len(T0),40000):
     k=slice(j,j+40000);a,b=T0[k],T1[k];ub,val,flag,queries,cnts=calc_bounds(a,b,V,Fb,M);checked+=queries
     for key in counters:counters[key]+=cnts[key]
     invalid+=int(flag.sum());maxD=max(maxD,float(val.max(initial=0)));boundmax=max(boundmax,float(ub.max(initial=0)))
     bad=val>threshold;badHits+=int(bad.sum())
     for i in np.flatnonzero(bad.any(1))[:20]:
      t=int(np.argmax(val[i]));pt=a[i,t]if t<3 else a[i].mean(0);wits.append(dict(level=level,originalChild=int(pid[j+i]),originalParent=int(parents[pid[j+i]]),sourceMm=pt.tolist(),extraMm=float(val[i,t])))
     keep.append(ub>threshold)
    keep=np.concatenate(keep);cert=int((~keep).sum());resolved+=cert
    row=dict(level=level,triangles=len(T0),certified=cert,remaining=int(keep.sum()),remainingSourceAreaMm2=float(area(T0[keep]).sum()),sampleQueries=checked,invalidNumerical=invalid,adverseSampleHits=badHits,maxExtraMm=maxD,maxUpperBoundMm=boundmax if np.isfinite(boundmax)else None,certificationCounts=counters)
    hist.append(row);print(bone,row,flush=True)
    if badHits:stop='adverse';break
    if not keep.any():stop='allNumericallyBounded';break
    T0=split(T0[keep]);T1=split(T1[keep]);pid=np.tile(pid[keep],4)
   else:stop='levelBudget'
 rec=dict(bone=bone,totalOriginalTriangles=len(F),outsideAABB=outside,broadOriginalTriangles=len(ids),sourceAreaMm2=totalArea,uniqueQueryCount=checked,levels=hist,adverseWitnesses=wits[:40],stop=stop,seconds=time.time()-boneStart,unresolvedLastLevel=hist[-1]['remaining']if hist else 0)
 out.append(rec);(G/('fancompact-tight-bone-'+mode+'-1700.json')).write_text(json.dumps(dict(scope=__doc__,mode=name,angle=105,thresholdMm=threshold,rows=out,seconds=time.time()-ts,releaseReady=False),indent=2))
 print('DONE',bone,stop,rec['unresolvedLastLevel'],flush=True)
