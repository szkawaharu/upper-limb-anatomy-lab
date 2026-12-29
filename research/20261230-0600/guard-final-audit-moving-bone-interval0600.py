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

# Exact source field at fixed plane=90, elevation cell [87,90]. At final
# plane knot the bicubic equals the last elevation cubic.
field=json.load(open('../../work0600/field0600.json'));assert field['signature']==iv['fieldSignature'];assert hashlib.file_digest(open('anatomy/shoulder-pose-field-v076.js','rb'),'sha256').hexdigest()==iv['fieldSHA']
ek=field['elevationKnots'];pk=field['planeKnots'];i=ek.index(87);assert ek[i-1:i+3]==[84,87,90,93]and pk[-1]==90
a,b,c,d=np.array(field['values']).reshape(len(ek),len(pk),6)[i-1:i+3,-1];h=3.;m=(c-a)*.5;n=(d-b)*.5;bb=3*(c-b)-2*m-n;cc=2*(b-c)+m+n
tt=np.clip(np.divide(-bb,3*cc,out=np.zeros_like(bb),where=cc!=0),0,1)
der=np.maximum.reduce([np.abs(m),np.abs(m+2*bb+3*cc),np.abs(m+2*bb*tt+3*cc*tt*tt)])/h*np.pi/180+1e-10
acc=np.maximum(np.abs(2*bb),np.abs(2*bb+6*cc))/h**2*np.pi/180+1e-10
# R product bound: ||R'||<=sum|angle'|, ||R''||<=sum|angle''|+sum|angle'|².
# SC-AC and AC-GH links use the proximal rotation; humerus absolute orientation
# is single constant-axis rotation at 1 degree per degree.
R0=rig['87'];SC=np.array(R0['clavicle']['rest'])/s;AC=np.array(R0['scapula']['rest'])/s;GH=np.array(R0['humerus']['rest'])/s;L1=N(AC-SC);L2=N(GH-AC)
vc=float(der[:3].sum());ac=float(acc[:3].sum()+vc*vc);vs=float(der.sum());asc=float(acc.sum()+vs*vs);vh=np.pi/180;ah=vh**2
M={'clavicle':(vc,ac,0.,0.),'scapula':(vs,asc,L1*vc,L1*ac),'humerus':(vh,ah,L1*vc+L2*vs,L1*ac+L2*asc)}
res={'scope':'Three moving source bones. Numerical whole-triangle continuous rest-relative depth enclosure. Exact validated field cubic derivative norm bounds, moving inverse transform chord curvature plus trapezius analytic attachment and F32 pad. Not directed-rounded or clinical.','candidateSHA':deltaProof['candidateSHA'],'inheritedRelativeSHA':deltaProof['baseSHA'],'inheritedGuardSHA':deltaProof['guardSHA'],'intervalIndices':[94,95],'changedDeltaFaces':len(cf),'fieldSHA':iv['fieldSHA'],'fieldFirstDerivativeBoundsRadPerDeg':der.tolist(),'fieldSecondDerivativeBoundsRadPerDeg2':acc.tolist(),'linkLengthsMm':[float(L1),float(L2)],'globalTrapPadMm':pad,'rows':[],'releaseReady':False}
o=Path('../../work0600/stage/research/20261230-0600/guard-final-moving-bone-interval0600.json')
Hh=float(A[1]-A[0]);assert Hh==1/32
# At each candidate interval use inverse-rigid transform at native endpoints.
# For exact world chord w(t), y=R^T(w-p)+rest, bound second derivative
# ||R''|| max||w-p|| +2 ||R'||(||w'||+||p'||)+||p''||.
# Endpoint chord error <= h² max||y''||/8. Native accepted world trajectory
# differs from world chord by prior global pin/F32 pad; rigid inverse is isometry.
R128={round(r['elev']*128):r['bones'] for r in json.load(open('/tmp/rig1280530.json'))['rows']}
def audit_interval(rt,qa,qb,padI):
 active=((np.minimum(qa.min(1),qb.min(1))-padI<=bone.hi)&(bone.lo<=np.maximum(qa.max(1),qb.max(1))+padI)).all(1)
 ids=cf[active];rt=rt[active];qa=qa[active];qb=qb[active];outside=len(cf)-len(ids);visited=0;cert=outside;unknown=set();mx=0.;mb=0.;maxlevel=0;ntime=0
 for level in range(32):
  if not len(ids):break
  visited+=len(ids);maxlevel=level
  if visited>3000000:unknown.update(ids.tolist());break
  r=rt.mean(1);q=(qa.mean(1)+qb.mean(1))*.5;ra=N(rt-r[:,None]).max(1);rb=np.maximum(N(qa-q[:,None]).max(1),N(qb-q[:,None]).max(1))+padI
  sr=bone.signed(r,False);sq=bone.signed(q,False);dr=np.maximum(-sr,0);dq=np.maximum(-sq,0);extra=dq-dr;upper=np.maximum(rb-sq+reserve,0)-np.maximum(-sr-ra-reserve,0)
  upper=np.minimum(upper,np.maximum(N(qa-rt).max(1),N(qb-rt).max(1))+padI+reserve)
  mx=max(mx,float(extra.max(initial=0)));ok=upper<=tol;cert+=int(ok.sum());mb=max(mb,float(upper[ok].max(initial=0)));keep=~ok
  if not keep.any():break
  rt,qa,qb,ids=rt[keep],qa[keep],qb[keep],ids[keep]
  if level==31:unknown.update(ids.tolist());break
  # Both spatial and temporal splitting preserve the original endpoint hull
  # and the full fixed curvature padding as a conservative envelope.
  ls=N(rt[:,[1,2,0]]-rt)+N(qa[:,[1,2,0]]-qa)+N(qb[:,[1,2,0]]-qb);sp=ls.max(1);tm=N(qa-qb).max(1);tmask=tm*2>sp
  ntime+=int(tmask.sum());smask=~tmask
  edge=np.argmax(ls[smask],axis=1);r1=split(rt[smask],edge);a1=split(qa[smask],edge);b1=split(qb[smask],edge)
  mid=(qa[tmask]+qb[tmask])*.5;r2=np.repeat(rt[tmask],2,0);a2=np.stack([qa[tmask],mid],1).reshape(-1,3,3);b2=np.stack([mid,qb[tmask]],1).reshape(-1,3,3)
  rt=np.concatenate([r1,r2]);qa=np.concatenate([a1,a2]);qb=np.concatenate([b1,b2]);ids=np.concatenate([np.repeat(ids[smask],2),np.repeat(ids[tmask],2)])
 return {'outsideFaces':outside,'visitedCells':visited,'certifiedCells':cert,'maxSampleExtraMm':mx,'maxCertifiedUpperMm':mb,'maxDepth':maxlevel,'temporalSplits':ntime,'unresolvedFaces':sorted(unknown)}
for name in ['clavicle','scapula','humerus']:
 fn=bs[name];data=(AT/fn).read_bytes();rr=ids[fn[:-4]];assert H(data)==rr['sha256'];assert hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==rr['gitBlobSha1']
 bone=Bone(fn,identity);ed=vtk.vtkFeatureEdges();ed.SetInputData(bone.poly);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();assert ed.GetOutput().GetNumberOfCells()==0
 vR,aR,vp,ap=M[name];record={'bone':name,'sourceSHA':H(data),'closedManifoldEdgeTest':True,'rotationFirstNormBound':vR,'rotationSecondNormBound':aR,'translationFirstNormBoundMm':vp,'translationSecondNormBoundMm':ap,'rows':[]}
 W=Z[:,ff].astype(float)/s
 for i in [94,95]:
  r0=rig[str(float(A[i])).removesuffix('.0')][name];r1=rig[str(float(A[i+1])).removesuffix('.0')][name];p0=np.array(r0['p'])/s;p1=np.array(r1['p'])/s;rs=np.array(r0['rest'])/s;assert np.array_equal(rs,np.array(r1['rest'])/s)
  a0=W[i];a1=W[i+1];spd=float(N(a1-a0).max()/Hh);radmax=max(float(N(a0-p0).max()),float(N(a1-p1).max()))+vp*Hh
  curv=(aR*radmax+2*vR*(spd+vp)+ap)*Hh**2/8;padI=pad+curv+1e-7
  qa=Rotation.from_quat(r0['q']).inv().apply((a0-p0).reshape(-1,3)).reshape(a0.shape)+rs
  qb=Rotation.from_quat(r1['q']).inv().apply((a1-p1).reshape(-1,3)).reshape(a1.shape)+rs
  # Independent direct 3 quarter rigid inverse evaluations on actual source
  # chord with analytic pinned clavicle positions. Must lie within computed pad.
  maxobs=0.
  for j in [1,2,3]:
   t=j/4;k=round((A[i]+t/32)*128);r=R128[k][name];w=(a0*(1-t)+a1*t)
   pc=C[ff]==2
   if pc.any():
    rc=R128[k]['clavicle'];x=rest[pc];w[pc]=Rotation.from_quat(rc['q']).apply(x-np.array(rc['rest'])/s)+np.array(rc['p'])/s
   fixed=C[ff]==1;w[fixed]=rest[fixed];w=(w*s).astype('<f4').astype(float)/s
   y=Rotation.from_quat(r['q']).inv().apply((w-np.array(r['p'])/s).reshape(-1,3)).reshape(w.shape)+rs
   observed=float(N(y-((1-t)*qa+t*qb)).max());maxobs=max(maxobs,observed);assert observed<=padI+1e-10,(name,i,j,observed,padI)
  rr=audit_interval(rest,qa,qb,padI);record['rows'].append({'start':float(A[i]),'end':float(A[i+1]),'inverseChordPadMm':padI,'maxObservedQuarterDeviationMm':maxobs,**rr})
  if i%4==0 or rr['unresolvedFaces']:print(name,i,'pad',padI,'visited',rr['visitedCells'],'max',rr['maxCertifiedUpperMm'],'unresolved',len(rr['unresolvedFaces']),flush=True)
  # Save each interval durably in local result for interruption recovery.
  o.write_text(json.dumps({**res,'rows':res['rows']+[record]},indent=2))
 record.update({'unresolved':sum(len(r['unresolvedFaces'])for r in record['rows']),'visitedCells':sum(r['visitedCells']for r in record['rows']),'intervals':len(record['rows'])});res['rows'].append(record);o.write_text(json.dumps(res,indent=2));print(name,'done',record['unresolved'],record['visitedCells'],flush=True)
res['summary']={'bones':len(res['rows']),'unresolved':sum(r['unresolved']for r in res['rows']),'visitedCells':sum(r['visitedCells']for r in res['rows']),'maximumPadMm':max(r['inverseChordPadMm']for b in res['rows']for r in b['rows']),'maximumObservedQuarterDeviationMm':max(r['maxObservedQuarterDeviationMm']for b in res['rows']for r in b['rows'])};o.write_text(json.dumps(res,indent=2));print(res['summary'])
