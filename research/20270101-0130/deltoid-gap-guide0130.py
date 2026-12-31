"""Map visible source-relative bone gaps to exact shared deltoid
source coordinates and true fixed owner support. Select only free
non-owner-supported guides, stop short of bone. No reassignment or
geometry change; next solver must guard actual neighbors and all bones."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,collections
D=Path('../grid1400');G=Path('../grid0130');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
a=np.load(D/'shared-midpost-canonical-partition-h6-p000/shared-midpost-canonical-partition2100.npz');rr=json.load(open(D/'shared-midpost-canonical2100/manifest.json'))['ranges'];p=Path('../grid0100/C-payload');m=json.load(open(p/'manifest.json'));field=np.load('research/20270101-0000/direct-broad-normal0000.npz');own=np.union1d(field['pinScapula'],field['pinHumerus']);fixed=np.union1d(own,np.setdiff1d(field['posteriorFrozenNodes'],field['locallyReleasedPosteriorNodes']));s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
data={}
for r in rr:
 k=r['id'];s,e,f0,f1=(r[n]for n in ['vertexStart','vertexEnd','faceStart','faceEnd']);mask=(a['parent']>=f0)&(a['parent']<f1);ix=np.union1d(np.arange(s,e),np.unique(a['faces'][mask]));F=np.searchsorted(ix,a['faces'][mask]).astype('<u4');X=a['source'][ix].astype(float)/S;q=next(x for x in m['rows']if x['mode']=='pose-135'and x['kind']==k);assert H(F.tobytes())==q['facesSHA']
 def rd(k,sha,t):b=(p/q[k]).read_bytes();assert H(b)==q[sha];return np.frombuffer(b,t).reshape(-1,3)
 Y=(rd('hi','highSHA','<f4').astype(float)+rd('lo','lowSHA','<f4'))/S;j,w=weights(X,field['lo'],field['n'],float(field['step']));assert np.max(abs(np.einsum('ij,ijk->ik',w,field['field'][j])-Y))<2e-9;data[k]=X,Y,F
v=json.load(gzip.open(G/'source-relative-gap-witnesses0130.json.gz'));groups=collections.defaultdict(list)
for x in v:
 k=x['sourceNearestMuscle']
 if k not in data:continue
 X,Y,F=data[k];fi=x['posedMuscleFace'];b=np.array(x['posedMuscleBary']);p=b@X[F[fi]];v0=b@Y[F[fi]];assert np.linalg.norm(v0-np.array(x['posedMuscleClosestMm']))<1e-8;tar=np.array(x['bonePosedMm']);ray=tar-v0;dist=np.linalg.norm(ray);j,w=weights(p[None,:],field['lo'],field['n'],float(field['step']));free=float((w*(~np.isin(j,fixed))).sum());trueFree=float((w*(~np.isin(j,own))).sum())
 shift=max(0,min(.4,dist-max(.4,x['sourceDistanceMm'])));groups[(x['bone'],k)].append(dict(muscle=k,bone=x['bone'],source=p.tolist(),current=v0.tolist(),safeDelta=(ray/max(dist,1e-12)*shift).tolist(),safeAlpha=1.,weight=float(min(x['sourceSeparationIncreaseMm'],5)),freeWeight=free,trueOwnerFreeWeight=trueFree,bonePosedMm=tar.tolist(),boneSourceMm=x['boneSourceMm'],sourceDistanceMm=x['sourceDistanceMm'],poseDistanceMm=dist,sourceSeparationIncreaseMm=x['sourceSeparationIncreaseMm'],yaw=x['yaw'],pixel=x['pixel']))
rows=[];summ=[]
for (b,k),v in groups.items():
 seen=set();sel=[]
 for x in sorted(v,key=lambda x:-x['weight']):
  if x['freeWeight']<=1e-8:continue
  key=tuple(np.floor(np.array(x['source'])/1.25).astype(int))
  if key in seen:continue
  seen.add(key);sel.append(x)
 rows+=sel;Q=np.array([x['source']for x in v]);summ.append(dict(bone=b,muscle=k,witnesses=len(v),trueOwnerAllFixed=sum(x['trueOwnerFreeWeight']<=1e-8 for x in v),temporaryAllFixed=sum(x['freeWeight']<=1e-8 for x in v),sourceBoundsMm=[Q.min(0).tolist(),Q.max(0).tolist()],selected=len(sel),medianFreeWeight=float(np.median([x['freeWeight']for x in v])),gapIncreaseQuantiles=np.quantile([x['sourceSeparationIncreaseMm']for x in v],[0,.5,.9,1]).tolist()))
out=dict(scope=__doc__,candidate='direct-broad-normal0000',trueOwnerNodes=len(own),fixedNodes=len(fixed),groups=summ,rows=rows,releaseReady=False)
(G/'deltoid-gap-guide0130.json').write_text(json.dumps(out,indent=2));print(summ,flush=True)
