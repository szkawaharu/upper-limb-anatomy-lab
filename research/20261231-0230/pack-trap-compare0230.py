"""Extract exact historical p90 30/60 sample meshes from restored chart.
No new fitting, no reconstruction beyond pinned chart, no visual approval."""
from pathlib import Path
import json,hashlib,numpy as np,zipfile
from scipy.spatial.transform import Rotation
D=Path('work0230trap');P=D/'replay/recovery1226-1730/work/1730-p90-trap-0-60-joined.npz';H=lambda b:hashlib.sha256(b).hexdigest();h=hashlib.file_digest(open(P,'rb'),'sha256').hexdigest();assert h=='1b864d7568c3bb5641797f01524a4f1e58d201ce880cd4a9b925a6cf79f846d2'
O=D/'payload';O.mkdir(exist_ok=True);z=np.load(P);F=z['sourceFaces'].astype('<u4');X=z['rest'];C=z['classes'];A=z['anglesDeg'];Q=z['nodesWorldFloat32'];s=.00555
assert X.shape==(62635,3)and F.shape==(125292,3)and len(C)==len(X)and A[0]==0 and A[-1]==60
rig=json.load(open(D/'rig-trap0230.json'));hr=json.load(open(D/'replay/rig090_0500.json'));rows=[]
for a in [30,60]:
 ix=np.flatnonzero(A==a);assert len(ix)==1;q=Q[ix[0]].astype('<f4');b=rig[str(a)]['clavicle'];o=next(x for x in hr['rows']if x['plane']==90 and x['elev']==a)['bones']['clavicle']
 owner=np.asarray(X).copy();owner[C==2]=Rotation.from_quat(o['q']).apply(X[C==2]-np.asarray(o['rest'])/s)+np.asarray(o['p'])/s
 exact=(owner*s).astype('<f4');assert np.array_equal(q[C!=0],exact[C!=0])
 expected=X.copy();expected[C==2]=Rotation.from_quat(b['q']).apply(X[C==2]-np.asarray(b['rest'])/s)+np.asarray(b['p'])/s
 err=np.linalg.norm((q[C!=0].astype(float)-expected[C!=0]*s),axis=1)/s
 path=O/f'trap-{a}.f32';q.tofile(path);rows.append({'angle':a,'positionSHA':H(q.tobytes()),'historicalPinHighExact':True,'actualRigPinMaxMm':float(err.max()),'actualRigPinHighExact':bool(np.array_equal(q[C!=0],(expected[C!=0]*s).astype('<f4')))})
F.tofile(O/'trap-faces.u32');X.astype('<f8').tofile(O/'trap-rest-mm.f64');C.astype('u1').tofile(O/'trap-owner.u8');m={'scope':__doc__,'chartSHA':h,'sourceRestSHA':H(X.astype('<f8').tobytes()),'facesSHA':H(F.tobytes()),'classesSHA':H(C.astype('u1').tobytes()),'vertices':len(X),'faces':len(F),'ownerCounts':{str(k):int((C==k).sum()) for k in np.unique(C)},'rows':rows,'rig':rig,'historicalOwnProofSHA':H((P.parent/'1730-p90-trap-0-60-own-proof.json').read_bytes()),'releaseReady':False};(O/'trap-compare-manifest.json').write_text(json.dumps(m,indent=2));print(m)
files=[]
with zipfile.ZipFile(D/'trap-compare-payload0230.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9)as zz:
 for p in sorted(O.iterdir()):
  b=p.read_bytes();zz.writestr(p.name,b);files.append({'file':p.name,'bytes':len(b),'sha256':H(b)})
b=(D/'trap-compare-payload0230.zip').read_bytes();parts=[]
for i in range(0,len(b),285000):
 p=D/f'trap-compare-payload0230.part{i//285000:02d}';q=b[i:i+285000];p.write_bytes(q);parts.append({'file':p.name,'bytes':len(q),'sha256':H(q)})
with zipfile.ZipFile(D/'trap-compare-payload0230.zip')as zz:assert zz.testzip()is None and all(H(zz.read(x['file']))==x['sha256']for x in files)
(D/'trap-compare-payload0230.json').write_text(json.dumps({'scope':'Exact two historical pose slices, refined source faces/rest/owners and matched measured rig. No full trajectory duplicate.','zipSHA':H(b),'bytes':len(b),'files':files,'parts':parts,'releaseReady':False},indent=2));print('pack',len(b),len(parts),H(b))
