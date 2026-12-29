"""Conservative numeric absolute edge/face ratio interval enclosure for time-corrected track.
For free nodes exact moving chord plus F32 rounding; fixed thorax nodes exact F32;
clavicle analytic pins use verified curvature envelope and two F32 roundings.
Bernstein cross-product hull upper, projection lower; exact linear edge norm.
Only declared interval model, no directed rounding or clinical claim.
"""
import hashlib,json,numpy as np
from pathlib import Path
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1)
D=Path('../../work0600/stage/research/20261230-0600');p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');c=D/'absolute-contact-guard-final0600.npz';sha=hashlib.file_digest(open(c,'rb'),'sha256').hexdigest();assert sha==json.load(open(D/'guard-final-edge0600.json'))['candidateSHA']
z=np.load(c);A=z['angles'];X=p['rest'];F=p['sourceFaces'];C=p['classes'];B=p['nodesWorldFloat32'];B[:,z['index']]=z['position'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
L=N(X[E[:,1]]-X[E[:,0]]);AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));assert L.min()>0 and AA.min()>0
ref=json.load(open('../stage/research/20261230-0530/ramp-nonadjacent-interval0530.json'));curv=ref['wholeTrackInflationMm']-ref['roundingEnvelopeMm'];assert curv>0
def edge_bound(q0,q1,err):
 d0=q0[:,1]-q0[:,0];d1=q1[:,1]-q1[:,0];d=d1-d0;t=np.clip(-np.sum(d*d0,1)/np.maximum(np.sum(d*d,1),1e-30),0,1);low=N(d0+t[:,None]*d)-err;high=np.maximum(N(d0),N(d1))+err
 return low,high
def face_bound(q0,q1,err):
 a=q0[:,1]-q0[:,0];b=q0[:,2]-q0[:,0];c=q1[:,1]-q1[:,0];d=q1[:,2]-q1[:,0]
 k0=np.cross(a,b);k1=(np.cross(a,d)+np.cross(c,b))*.5;k2=np.cross(c,d);km=(k0+2*k1+k2)*.25;n=km/np.maximum(N(km)[:,None],1e-30)
 low=np.minimum(np.minimum(np.sum(k0*n,1),np.sum(k1*n,1)),np.sum(k2*n,1))
 high=np.maximum(np.maximum(N(k0),N(k1)),N(k2))
 e1=err[:,0]+err[:,1];e2=err[:,0]+err[:,2];x=e1*np.maximum(N(b),N(d))+e2*np.maximum(N(a),N(c))+e1*e2
 return low-x,high+x
def check(base0,base1,err,ids,shape,scale):
 src=base0[shape];dst=base1[shape];rs=scale;eps=err[shape];isface=(shape.shape[1]==3)
 def bounds(a,b,errs,ref):
  if isface:l,h=face_bound(a,b,errs)
  else:l,h=edge_bound(a,b,errs.sum(1))
  return l/ref,h/ref
 lo,hi=bounds(src,dst,eps,rs);ok=(lo>=.5)&(hi<=2);un=~ok;uncertain=ids[un];minLower=float(lo[ok].min(initial=2));maxUpper=float(hi[ok].max(initial=0));upperBound0=int((hi>2).sum());lowerBound0=int((lo<.5).sum());ct=len(ids);cells=ct
 a=src[un];b=dst[un];er=eps[un];rs=rs[un];ids0=uncertain
 # Subdivide chord control points, still retaining full analytic pin and
 # rounding envelope over subinterval; safe but can retain unresolved.
 for dep in range(9):
  if not len(ids0):break
  m=(a+b)*.5;a,b=np.stack([a,m],1).reshape(-1,shape.shape[1],3),np.stack([m,b],1).reshape(-1,shape.shape[1],3)
  er=np.repeat(er,2,0);rs=np.repeat(rs,2);ids0=np.repeat(ids0,2);cells+=len(ids0)
  l,h=bounds(a,b,er,rs);ok=(l>=.5)&(h<=2);minLower=min(minLower,float(l[ok].min(initial=2)));maxUpper=max(maxUpper,float(h[ok].max(initial=0)))
  keep=~ok;a,b,er,rs,ids0=a[keep],b[keep],er[keep],rs[keep],ids0[keep]
  if len(ids0)>500000:break
 return {'initialUnresolved':len(uncertain),'initialUpperUnresolved':upperBound0,'initialLowerUnresolved':lowerBound0,'unresolvedIds':np.unique(ids0).tolist(),'unresolvedCells':len(ids0),'cells':cells,'minCertifiedLower':minLower,'maxCertifiedUpper':maxUpper}
rows=[];out={'scope':__doc__,'candidateSHA':sha,'curvatureEnvelopeMm':curv,'rows':rows,'releaseReady':False};O=D/'guard-final-absolute-interval0600.json'
for i in range(len(A)-1):
 q0=B[i].astype(float)/S;q1=B[i+1].astype(float)/S
 # Absolute F32 spacing on component bound, next representable spacing.
 raw=np.maximum(np.abs(B[i]),np.abs(B[i+1]));ulp=np.spacing(raw).astype(float)/S
 # Half spacing suffices for a free chord rounded only on final conversion.
 # Include conservative two F32 roundings for original analytic pins.
 eps=N(ulp*.5);eps[C==1]=0;eps[C==2]=N(ulp[C==2])+curv
 # Small arithmetic reserve below F32 rounding; numerical, not interval arithmetic.
 eps+=1e-9
 e=check(q0,q1,eps,np.arange(len(E)),E,L);f=check(q0,q1,eps,np.arange(len(F)),F,AA)
 row={'start':float(A[i]),'end':float(A[i+1]),'edge':e,'face':f};rows.append(row)
 if i%8==0 or f['unresolvedIds'] or e['unresolvedIds']:print(i,'edge',len(e['unresolvedIds']),e['initialUnresolved'],'face',len(f['unresolvedIds']),f['initialUnresolved'],flush=True)
 O.write_text(json.dumps(out,indent=2))
out['summary']={'intervals':len(rows),'edgeUnresolvedInstances':sum(len(r['edge']['unresolvedIds'])for r in rows),'faceUnresolvedInstances':sum(len(r['face']['unresolvedIds'])for r in rows),'uniqueUnresolvedEdges':sorted({i for r in rows for i in r['edge']['unresolvedIds']}),'uniqueUnresolvedFaces':sorted({i for r in rows for i in r['face']['unresolvedIds']}),'initialUnresolved':sum(r['edge']['initialUnresolved']+r['face']['initialUnresolved']for r in rows)}
O.write_text(json.dumps(out,indent=2));print(out['summary'],flush=True)
