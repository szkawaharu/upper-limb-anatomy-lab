"""Original 82 pinned bones, within-frame changed-support sample comparisons.
Rest original same coordinates, same actual calibrated pose for both candidate
and baseline. No release, interval, whole-triangle or clinical proof."""
import json,re,hashlib,numpy as np,sys
from pathlib import Path
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
H=lambda b:hashlib.sha256(b).hexdigest()
AT=Path('/tmp/atlas0530');s=.00555
R=Path('research');exec(compile((R/'fixed_contact0530.py').read_text().split('class Bone:')[1].split('rows=[]')[0].join(['class Bone:','']),'bone helper','exec'))
atlas=json.loads(Path('../atlas0530.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);assert atlas['allPassed'];ids={v['id']:v for v in atlas['verified']}
rig=json.load(open('/tmp/native-lat0530/expected-bones.json'))
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');qpath=Path('/tmp/ramp0530.npz');assert hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest()=='422793bec4baebbbe17cafb48b20bdbb4d3e1e2ae2982c2a8db17148b4ec61ee';q=np.load(qpath)
X=p['rest'];F=p['sourceFaces'];C=p['classes'];A=p['anglesDeg'];B=p['nodesWorldFloat32'];I=q['index'];V=q['position'];assert np.array_equal(A,q['angles']) and not C[I].any()
Z=B.copy();Z[:,I]=V;assert np.array_equal(B[:,C!=0],Z[:,C!=0])
cf=np.flatnonzero(np.isin(F,I).any(1));ff=F[cf];e=np.unique(np.sort(ff[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def sample(x):return np.concatenate([x[I],x[e].mean(1),x[ff].mean(1)])
X0=sample(X);chosen=np.flatnonzero(A*2==np.round(A*2)) if '--all' not in sys.argv else np.arange(len(A))
bs={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));assert len(man)==79;bs.update({r['id']:r['file']for r in man});assert len(bs)==82
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
Y=[sample(B[i].astype(float)/s)for i in chosen];W=[sample(Z[i].astype(float)/s)for i in chosen];rows=[]
out={'scope':__doc__,'sourceChartSHA':str(q['sourceSHA']),'candidateSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'changedSupport':len(I),'changedFaces':len(cf),'samplesPerBone':len(X0),'angles':[float(A[i])for i in chosen],'boneCount':len(bs),'rows':rows,'releaseReady':False};output=Path('../stage/research/20261230-0530/ramp-bone-'+('all' if '--all' in sys.argv else 'seven')+'0530.json')
for n,fn in bs.items():
 data=(AT/fn).read_bytes();rr=ids[fn[:-4]];assert H(data)==rr['sha256']and hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==rr['gitBlobSha1'];bone=Bone(fn,identity);rest=np.maximum(-bone.signed(X0,False,.5),0)
 for j,i in enumerate(chosen):
  k=str(float(A[i])).removesuffix('.0');r=rig[k].get(n,identity);bone.rot=Rotation.from_quat(r['q']);bone.p=np.array(r['p'])/s;bone.rest=np.array(r['rest'])/s
  before=np.maximum(-bone.signed(Y[j],True,.5),0);after=np.maximum(-bone.signed(W[j],True,.5),0);x0=before-rest;x1=after-rest;d=after-before;new=np.flatnonzero((x1>.1)&(x0<=.1));worse=np.flatnonzero(d>.1)
  rows.append({'bone':n,'angle':float(A[i]),'baselineExtraOverPoint1':int((x0>.1).sum()),'candidateExtraOverPoint1':int((x1>.1).sum()),'newOverPoint1':len(new),'worseOverPoint1':len(worse),'maxBefore':float(x0.max(initial=0)),'maxAfter':float(x1.max(initial=0)),'maxWorse':float(d.max(initial=0)),'newWitness':new.tolist(),'worseWitness':worse.tolist()})
 print(n,'new',sum(x['newOverPoint1']for x in rows if x['bone']==n),'worse',sum(x['worseOverPoint1']for x in rows if x['bone']==n),flush=True);output.write_text(json.dumps(out,indent=2))
out['complete']=len(rows)==len(chosen)*82;out['summary']={'rows':len(rows),'new':sum(x['newOverPoint1']for x in rows),'worse':sum(x['worseOverPoint1']for x in rows),'maxWorse':max(x['maxWorse']for x in rows)};output.write_text(json.dumps(out,indent=2));print(out['summary'],flush=True)
