"""Adaptive source-relative signed-depth stress test for decoded middle
trapezius 105° surface versus clavicle and scapula. A triangle wholly
outside posed-bone AABB cannot penetrate. For other triangles use the
sum-of-distances Lipschitz bound on source and pose signed depth,
subdivide unresolved triangles without weakening the 0.1 mm threshold.
Native signed distances are numerical, not an interval/exact proof."""
from pathlib import Path
import numpy as np,json,hashlib,time,importlib.util
from scipy.spatial.transform import Rotation
s=Path('research/20261231-1630/dense-local-h2-bone1630.py').read_text()
# Reuse pinned atlas reader and checked native query machinery, not
# full sample preparation/audit (avoids duplicate dense baseline).
s0=s[:s.index("seed='middle-a105")]+s[s.index("sr=json.load(open(R/'receipt.json'))"):s.index("out=[];summary=")]
exec(compile(s0,'adaptive-bone-prep','exec'))
P=D/'middle-last-local-h2-1600-combined-lastdense1630-part';r=json.load(open(P/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
def rd(file,typ,sha):
 b=(P/file).read_bytes();assert H(b)==sha;return np.frombuffer(b,typ).reshape(-1,3)
X=rd('middle-source-mm.bin','<f8',r['sourceMmSHA']);Y=rd('middle-decoded.bin','<f8',r['decodedSHA'])/S;F=rd('middle-faces.bin','<u4',r['facesSHA']);parents=np.fromfile(P/'middle-parents.bin','<u4');assert H(parents.tobytes())==r['parentSHA'];out=[]
for bone in ['scapula','clavicle']:
 V,Fb=mesh(bones[bone]);lo=V.min(0);hi=V.max(0);rot=Rotation.from_quat(rig[bone]['q']);p=np.array(rig[bone]['p'])/S;rest=np.array(rig[bone]['rest'])/S;Yb=rot.inv().apply(Y-p)+rest;Sx=X[F];Sy=Yb[F]
 broad=((Sy.min(1)<=hi)&(Sy.max(1)>=lo)).all(1);ids=np.flatnonzero(broad);outside=int((~broad).sum());T0=Sx[ids];T1=Sy[ids];pid=ids.copy();checked=0;resolved=outside;wits=[];hist=[]
 with nd.Mesh(V,Fb) as M:
  def dd(A):
   a=A.reshape(-1,3);mask=((a>=lo)&(a<=hi)).all(1);d=np.zeros(len(a));ix=np.flatnonzero(mask)
   for ii in range(0,len(ix),150000):
    i=ix[ii:ii+150000];ds,_,_,flag,_=M.query(a[i],threads=4);assert not np.any((flag!=0)&(np.abs(ds)>1e-6));d[i]=np.maximum(-ds,0)
   return d.reshape(A.shape[:-1])
  for level in range(7):
   if not len(T0):break
   if len(T0)>500000 or time.time()-ts>180:break
   val=dd(T1)-dd(T0);checked+=val.size;bad=val>.1;bn=np.flatnonzero(bad.any(1))
   for i in sorted(bn,key=lambda i:float(val[i].max()),reverse=True)[:20]:
    j=int(np.argmax(val[i]));wits.append(dict(level=level,originalChild=int(pid[i]),originalParent=int(parents[pid[i]]),sourceMm=T0[i,j].tolist(),extraMm=float(val[i,j])))
   # A conservative numerical upper bound from each vertex: over the
   # whole closed triangle the sum of source/posed distances is convex
   # and hence bounded by the max of the three vertex distances.
   ds=np.linalg.norm(T0[:,:,None,:]-T0[:,None,:,:],axis=-1)+np.linalg.norm(T1[:,:,None,:]-T1[:,None,:,:],axis=-1);ub=np.min(val+ds.max(2),axis=1)+1e-9
   cert=ub<=.1;resolved+=int(cert.sum());hist.append(dict(level=level,triangles=len(T0),certified=int(cert.sum()),adverseVertices=int(bad.sum()),maxExtra=float(val.max(initial=0)),remaining=int((~cert).sum())))
   print(bone,hist[-1],flush=True)
   if bad.any():break
   if level==6:break
   T0=T0[~cert];T1=T1[~cert];pid=pid[~cert]
   def split(T):
    a,b,c=T.transpose(1,0,2);d=(a+b)/2;e=(b+c)/2;f=(c+a)/2;return np.concatenate([np.stack([a,d,f],1),np.stack([d,b,e],1),np.stack([f,e,c],1),np.stack([d,e,f],1)])
   T0=split(T0);T1=split(T1);pid=np.tile(pid,4)
 out.append(dict(bone=bone,totalOriginalTriangles=len(F),outsideAABB=outside,remainingOriginalAtStart=int(broad.sum()),sampleQueries=checked,levels=hist,adverseWitnesses=wits,certifiedLeafCount=resolved,unresolvedLastLevel=hist[-1]['remaining']if hist else 0))
o=dict(scope=__doc__,angle=105,rows=out,seconds=time.time()-ts,releaseReady=False);print([(r['bone'],r['levels'][-1],len(r['adverseWitnesses']))for r in out],flush=True);(G/'adaptive-bone-surface1630.json').write_text(json.dumps(o,indent=2))
