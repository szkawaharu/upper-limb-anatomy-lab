"""Exact exported middle-deltoid stock CPU geometry, source bone proximity.
Point samples only; no claim of whole-triangle contact, clinical accuracy,
or new accepted attachment labels. The renderer's source mesh remains intact."""
from pathlib import Path
import json,hashlib,sys
import numpy as np
import trimesh
from scipy.spatial.transform import Rotation
root=Path(sys.argv[1]);dest=Path(sys.argv[2]);dest.mkdir(parents=True,exist_ok=True)
def H(p):return hashlib.sha256(p.read_bytes()).hexdigest()
report=json.loads((root/'result.json').read_text())
assert len(report['profiles'])==4 and report['readiness']['loaded']==17 and not report['pageErrors'] and not report['assetFailures']
def data(row,name,dt):
 m=row['raw'][name];p=root/m['name'];assert H(p)==m['sha256'] and p.stat().st_size==m['bytes'];return np.fromfile(p,dtype=dt)
r0=report['profiles'][0];X=data(r0,'rest','<f4').reshape(-1,3).astype(float);F=data(r0,'faces','<u4').reshape(-1,3).astype(int);W=data(r0,'weights','<f4').astype(float)
assert len(X)==len(W)==9016 and F.max()<len(X)
scale=.00555;offset=np.array([0.,1.70/scale,.08/scale]);origin=np.array([-14.,-72.,1341.])
def world_mm(p):return np.c_[-(p[:,0]-origin[0]),p[:,2]-origin[2],p[:,1]-origin[1]]+offset
bones={}
for name,file,sha in [('scapula','FMA13395.stl','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b'),('humerus','FMA23130.stl','6e26ad2b9794b136000abe2cc0b54cade989b943214e2149732cc2db2e337dce')]:
 p=Path('/tmp/upper-limb-atlas')/file;assert H(p)==sha;m=trimesh.load_mesh(p,process=True);m.vertices=world_mm(np.asarray(m.vertices));# atlas x reflection and axis swap give positive determinant
 bones[name]=m
def closest(b,x):
 out=[]
 for i in range(0,len(x),256):_,d,_=trimesh.proximity.closest_point(b,x[i:i+256]);out.append(d)
 return np.concatenate(out) if out else np.array([])
def describe(x):
 return dict(count=len(x),min=float(x.min(initial=np.inf)),median=float(np.median(x)),p95=float(np.quantile(x,.95)),max=float(x.max(initial=0)),over2=int((x>2).sum()),over5=int((x>5).sum()),over10=int((x>10).sum()))
rest=X/scale;ends={}
for name,mask in [('scapula',W==0),('humerus',W==1)]:
 fixedIds=np.flatnonzero(mask);ids=fixedIds if len(fixedIds) else np.argsort(W if name=='scapula' else -W)[:max(1,int(.01*len(W)))];d=closest(bones[name],rest[ids]);ends[name]={'fixedCount':int(len(fixedIds)),'method':'exact fixed vertices' if len(fixedIds) else 'missing fixed end: closest 1% weights diagnostic only, not fixed','weightRange':[float(W.min()),float(W.max())],'distance':describe(d),'farthest':[{'vertex':int(ids[j]),'distanceMm':float(d[j]),'restMm':rest[ids[j]].tolist()}for j in np.argsort(d)[-12:][::-1]],'watertight':bool(bones[name].is_watertight),'windingConsistent':bool(bones[name].is_winding_consistent)}
print('DELT_MID_REST '+json.dumps(ends),flush=True)
# For source closed bone only, signed inside samples; outside the face AABB use zero penetration.
def depth(b,p):
 if not b.is_watertight or not b.is_winding_consistent:return None
 lo,hi=b.bounds;idx=np.flatnonzero(((p>=lo)&(p<=hi)).all(1));ret=np.zeros(len(p))
 for i in range(0,len(idx),256):
  j=idx[i:i+256];ret[j]=np.maximum(trimesh.proximity.signed_distance(b,p[j]),0)
 return ret
base={name:depth(b,rest)for name,b in bones.items()}
tri=X[F];A=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1);valid=A>=1e-12
ref=[]
for row in report['profiles']:
 assert data(row,'rest','<f4').tobytes()==data(r0,'rest','<f4').tobytes() and np.array_equal(data(row,'faces','<u4').reshape(-1,3),F)and np.array_equal(data(row,'weights','<f4'),W)
 Q=data(row,'positions','<f4').reshape(-1,3).astype(float);q=Q[F];a=np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1);ratio=np.ones(len(F));ratio[valid]=a[valid]/A[valid];bad=valid&((ratio<.5)|(ratio>2))
 cats={'originTouch':bad&(W[F]==0).any(1),'insertionTouch':bad&(W[F]==1).any(1),'freeOnly':bad&((W[F]>0)&(W[F]<1)).all(1)}
 out={'elev':row['elev'],'yaw':row['yaw'],'bad':int(bad.sum()),'low':int((valid&(ratio<.5)).sum()),'high':int((valid&(ratio>2)).sum()),'categories':{k:int(v.sum())for k,v in cats.items()},'ratioRange':[float(ratio[valid].min()),float(ratio[valid].max())],'bones':{}}
 for name,end,mask in [('scapula','a',W==0),('humerus','b',W==1)]:
  t=row['pose'][end];R=Rotation.from_quat(t['q']);p=np.array(t['p']);r=np.array(t['rest']);expect=R.apply(X[mask]-r)+p;err=np.linalg.norm(expect-Q[mask],axis=1)/scale
  actual=R.inv().apply(Q-p)+r;dep=depth(bones[name],actual/scale);src=base[name];info={'maxFixedErrorMm':float(err.max()) if len(err) else None,'fixedCount':int(mask.sum())}
  if dep is not None and src is not None:
   increase=dep-src;idx=np.argsort(increase)[-12:][::-1];info.update(newOver010=int((increase>.1).sum()),maxAdditionalMm=float(increase.max(initial=0)),maxAbsoluteMm=float(dep.max(initial=0)),witnesses=[{'vertex':int(j),'weight':float(W[j]),'baseDepthMm':float(src[j]),'posedDepthMm':float(dep[j]),'additionalMm':float(increase[j])}for j in idx if increase[j]>.1])
  else:info['signedUnavailable']='source bone not closed and consistently oriented'
  out['bones'][name]=info
 ref.append(out);print('DELT_MID_POSE '+json.dumps(out),flush=True)
result={'scope':__doc__,'sourceReceiptSHA':H(root/'result.json'),'sourceMeshHashes':r0['raw'],'ends':ends,'poses':ref,'releaseEligible':False}
(dest/'result.json').write_text(json.dumps(result,indent=2)+'\n')
