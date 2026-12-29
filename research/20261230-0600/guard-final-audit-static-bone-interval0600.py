"""Targeted R2 numerical whole-triangle depth test, seven native static poses. Adaptive paired barycentric with signed-distance and motion bounds,
subdivision with 1-Lipschitz signed depth, conservative reserve; no directed-
rounded/continuous time/clinical claim. Any unresolved remains unpassed."""
import numpy as np,json,hashlib,re,time
from pathlib import Path
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
H=lambda b:hashlib.sha256(b).hexdigest()
AT=Path('/tmp/atlas0530');s=.00555;N=lambda x:np.linalg.norm(x,axis=-1)
R=Path('research');ss=(R/'fixed_contact0530.py').read_text();exec(compile(ss[ss.index('class Bone:'):ss.index('rows=[]')],'bone helper','exec'))
atlas=json.loads(Path('../atlas0530.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);assert atlas['allPassed'];ids={v['id']:v for v in atlas['verified']}
rig=json.load(open('/tmp/native-lat0530/expected-bones.json'));p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');qpath=Path('../../work0600/stage/research/20261230-0600/absolute-contact-guard-final0600.npz');assert hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest()=='a546bb31d57f38be3c4e8f77556e394b82c88638e2a2bc764cc631350704e1bd';q=np.load(qpath);X=p['rest'];F=p['sourceFaces'];C=p['classes'];A=p['anglesDeg'];Z=p['nodesWorldFloat32'];idx=q['index'];Z[:,idx]=q['position'];deltaProof=json.load(open('../../work0600/stage/research/20261230-0600/guard-final-delta0600.json'));assert deltaProof['candidateSHA']==hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest();cf=np.array(deltaProof['finalPatchFaceIds'],int);assert np.array_equal(cf,np.flatnonzero(np.isin(F,deltaProof['finalPatchNodes']).any(1)));ff=F[cf];rest=X[ff];chosen=np.flatnonzero(A*2==np.round(A*2))
bs={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));assert len(man)==79;bs.update({r['id']:r['file']for r in man});assert len(bs)==82
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]};tol=.1;reserve=.0005
def split(t,edge):
 i=np.arange(len(t));j=edge;k=(edge+1)%3;l=(edge+2)%3;a=t[i,j];b=t[i,k];c=t[i,l];m=(a+b)*.5;return np.stack([np.stack([a,m,c],1),np.stack([m,b,c],1)],1).reshape(-1,3,3)
def depth(bone,x):return np.maximum(-bone.signed(x,False),0)

# All 96 intervals. Trapezius free chord and analytic pin envelope from
# previous verified native runtime field, in static bone coordinates only.
iv=json.load(open('../stage/research/20261230-0530/ramp-nonadjacent-interval0530.json'))
assert iv['candidateSHA']==deltaProof['baseSHA'];assert float(np.spacing(np.float32(np.max(np.abs(Z))*1.01)))*np.sqrt(3)/s*1.2+1e-6<=iv['roundingEnvelopeMm']
pad=iv['wholeTrackInflationMm'];assert 0<pad<.0001
def audit_interval(rt,qa,qb):
 active=((np.minimum(qa.min(1),qb.min(1))-pad<=bone.hi)&(bone.lo<=np.maximum(qa.max(1),qb.max(1))+pad)).all(1)
 ids=cf[active];rt=rt[active];qa=qa[active];qb=qb[active];outside=len(cf)-len(ids);visited=0;cert=outside;bad=set();unknown=set();mx=0.;mb=0.;maxlevel=0
 # Each cell encloses every barycentric trajectory in its linear endpoint
 # hull, enlarged by the analytic pin/rounding envelope. Bisection is
 # spatial; if a bound fails do not presume safety.
 for level in range(25):
  if not len(ids):break
  visited+=len(ids);maxlevel=level
  if visited>3000000:unknown.update(ids.tolist());break
  r=rt.mean(1);q=(qa.mean(1)+qb.mean(1))*.5;ra=N(rt-r[:,None]).max(1);rb=np.maximum(N(qa-q[:,None]).max(1),N(qb-q[:,None]).max(1))+pad
  sr=bone.signed(r,False);sq=bone.signed(q,False);dr=np.maximum(-sr,0);dq=np.maximum(-sq,0);extra=dq-dr;upper=np.maximum(rb-sq+reserve,0)-np.maximum(-sr-ra-reserve,0)
  # Alternative conservative displacement bound over endpoint hull.
  upper=np.minimum(upper,np.maximum(N(qa-rt).max(1),N(qb-rt).max(1))+pad+reserve)
  mx=max(mx,float(extra.max(initial=0)));ok=upper<=tol;cert+=int(ok.sum());mb=max(mb,float(upper[ok].max(initial=0)));keep=~ok
  if not keep.any():break
  rt,qa,qb,ids=rt[keep],qa[keep],qb[keep],ids[keep]
  if level==24:unknown.update(ids.tolist());break
  edge=np.argmax(N(rt[:,[1,2,0]]-rt)+N(qa[:,[1,2,0]]-qa)+N(qb[:,[1,2,0]]-qb),axis=1);rt=split(rt,edge);qa=split(qa,edge);qb=split(qb,edge);ids=np.repeat(ids,2)
 return {'outsideFaces':outside,'visitedCells':visited,'certifiedCells':cert,'maxSampleExtraMm':mx,'maxCertifiedUpperMm':mb,'maxDepth':maxlevel,'unresolvedFaces':sorted(unknown)}

moving={n for rr in rig.values()for n in rr};assert moving=={'scapula','humerus','clavicle'}
Y=Z[:,ff].astype(float)/s;unionLo=Y[94:97].min((0,2));unionHi=Y[94:97].max((0,2))
res={'scope':'All 79 stationary pinned source bones, every changed triangle, last two affected native time intervals; other intervals inherit exact guard tray; rest-relative numeric signed depth enclosure. Analytic clavicle pin/F32 pad; moving bones separate.','candidateSHA':deltaProof['candidateSHA'],'inheritedRelativeSHA':deltaProof['baseSHA'],'inheritedGuardSHA':deltaProof['guardSHA'],'intervalIndices':[94,95],'changedDeltaFaces':len(cf),'intervalInflationMm':pad,'stationaryBones':79,'rows':[],'releaseReady':False}
o=Path('../../work0600/stage/research/20261230-0600/guard-final-static-bone-interval0600.json')
for name,fn in bs.items():
 if name in moving:continue
 data=(AT/fn).read_bytes();rr=ids[fn[:-4]];assert H(data)==rr['sha256'];assert hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==rr['gitBlobSha1']
 num=int(np.frombuffer(data,'<u4',count=1,offset=80)[0]);dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);raw=np.frombuffer(data,dt,count=num,offset=84)['v'].reshape(-1,3).astype(float);vv=np.c_[-(raw[:,0]+14),1.70/s+raw[:,2]-1341,raw[:,1]+72+.08/s];lo=vv.min(0);hi=vv.max(0)
 overlap=((unionLo-pad<=hi)&(lo<=unionHi+pad)).all(1)
 b={'bone':name,'sourceSHA':H(data),'overlapFaces':int(overlap.sum()),'rows':[]}
 if not overlap.any():
  b.update({'wholeTrackDisjointAABB':True,'intervals':2,'unresolved':0,'visitedCells':0});res['rows'].append(b);print(name,'whole track disjoint',flush=True);o.write_text(json.dumps(res,indent=2));continue
 bone=Bone(fn,identity);assert np.array_equal(lo,bone.lo)and np.array_equal(hi,bone.hi)
 ed=vtk.vtkFeatureEdges();ed.SetInputData(bone.poly);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0;b['closedManifoldEdgeTest']=closed
 if not closed:
  b.update({'intervals':2,'unresolved':int(overlap.sum())*2,'visitedCells':0,'unresolvedWholeTrackFaceIds':cf[overlap].tolist()});res['rows'].append(b);o.write_text(json.dumps(res,indent=2));print(name,'nonclosed',flush=True);continue
 for i in [94,95]:
  qa=Y[i];qb=Y[i+1];rr=audit_interval(rest,qa,qb);b['rows'].append({'start':float(A[i]),'end':float(A[i+1]),**rr})
  if i%16==0:print(name,i,rr['visitedCells'],len(rr['unresolvedFaces']),flush=True)
 b.update({'intervals':len(b['rows']),'unresolved':sum(len(r['unresolvedFaces'])for r in b['rows']),'visitedCells':sum(r['visitedCells']for r in b['rows'])});res['rows'].append(b);print(name,'complete',b['unresolved'],b['visitedCells'],flush=True);o.write_text(json.dumps(res,indent=2))
res['summary']={'bones':len(res['rows']),'unresolved':sum(r['unresolved']for r in res['rows']),'visitedCells':sum(r['visitedCells']for r in res['rows']),'wholeTrackDisjoint':sum(r.get('wholeTrackDisjointAABB',False)for r in res['rows'])};o.write_text(json.dumps(res,indent=2));print(res['summary'],flush=True)
