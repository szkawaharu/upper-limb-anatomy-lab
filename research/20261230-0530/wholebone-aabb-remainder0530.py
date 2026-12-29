"""Complete disjoint-source AABB exclusions for unprocessed static bones;
overlap remains unresolved, never declare it clear from sampled data."""
from pathlib import Path
import json,hashlib,numpy as np,re
D=Path('../stage/research/20261230-0530');p=json.load(open(D/'ramp-whole-bone-seven0530.json'));n0=len(p['rows']);done={r['bone']for r in p['rows']}
atlas=json.loads(Path('../atlas0530.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={r['id']:r for r in atlas['verified']};man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',Path('index.html').read_text()).group(1));x=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');q=np.load('/tmp/ramp0530.npz');A=x['anglesDeg'];Z=x['nodesWorldFloat32'];Z[:,q['index']]=q['position'];F=x['sourceFaces'];cf=np.flatnonzero(np.isin(F,q['index']).any(1));chosen=np.flatnonzero(A*2==np.round(A*2));Y=Z[chosen][:,F[cf]].astype(float)/.00555;lo=Y.min(2);hi=Y.max(2)
for r in man:
 n,fn=r['id'],r['file']
 if n in done:continue
 b=(Path('/tmp/atlas0530')/fn).read_bytes();assert hashlib.sha256(b).hexdigest()==ids[fn[:-4]]['sha256'];assert hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()==ids[fn[:-4]]['gitBlobSha1'];N=int(np.frombuffer(b,'<u4',count=1,offset=80)[0]);dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);raw=np.frombuffer(b,dt,count=N,offset=84)['v'].reshape(-1,3).astype(float);v=np.c_[-(raw[:,0]+14),1.70/.00555+raw[:,2]-1341,raw[:,1]+72+.08/.00555];a=v.min(0);c=v.max(0)
 for k,i in enumerate(chosen):
  overlap=((lo[k]<=c+1e-8)&(a<=hi[k]+1e-8)).all(1);u=cf[overlap]
  p['rows'].append({'bone':n,'angle':float(A[i]),'closed':None,'outsideFaces':len(cf)-len(u),'visitedCells':0,'certifiedCells':len(cf)-len(u),'maxSampleExtra':None,'maxCertifiedUpper':None,'maxDepth':0,'violationFaces':[],'unresolvedFaces':u.tolist(),'disjointAABBOnly':True})
p['complete']=len(p['rows'])==574;p['summary']={'rows':len(p['rows']),'adaptiveRows':n0,'disjointOnlyRows':len(p['rows'])-n0,'violations':sum(len(r['violationFaces'])for r in p['rows']),'unresolved':sum(len(r['unresolvedFaces'])for r in p['rows']),'unresolvedBones':sorted({r['bone']for r in p['rows']if r['unresolvedFaces']}),'maxSampleExtraMm':max(r['maxSampleExtra']or 0 for r in p['rows']),'visitedCells':sum(r['visitedCells']for r in p['rows'])};(D/'ramp-whole-bone-seven-final0530.json').write_text(json.dumps(p,indent=2));print(p['summary'])
