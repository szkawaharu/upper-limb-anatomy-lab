"""Numerical rest-relative depth bound on every changed triangle, 82 original
bone surfaces, seven native static poses. Adaptive paired barycentric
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
rig=json.load(open('/tmp/native-lat0530/expected-bones.json'));p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');qpath=Path('/tmp/ramp0530.npz');assert hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest()=='422793bec4baebbbe17cafb48b20bdbb4d3e1e2ae2982c2a8db17148b4ec61ee';q=np.load(qpath);X=p['rest'];F=p['sourceFaces'];C=p['classes'];A=p['anglesDeg'];Z=p['nodesWorldFloat32'];idx=q['index'];Z[:,idx]=q['position'];cf=np.flatnonzero(np.isin(F,idx).any(1));ff=F[cf];rest=X[ff];chosen=np.flatnonzero(A*2==np.round(A*2))
bs={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));assert len(man)==79;bs.update({r['id']:r['file']for r in man});assert len(bs)==82
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]};tol=.1;reserve=.0005
def split(t,edge):
 i=np.arange(len(t));j=edge;k=(edge+1)%3;l=(edge+2)%3;a=t[i,j];b=t[i,k];c=t[i,l];m=(a+b)*.5;return np.stack([np.stack([a,m,c],1),np.stack([m,b,c],1)],1).reshape(-1,3,3)
def depth(bone,x):return np.maximum(-bone.signed(x,False),0)
def audit(bone,rt,qt):
 # Exact paired triangle vertex positions in rest bone frame.
 # Outside AABB no penetration. For each subdivision, depth is 1-Lipschitz.
 active=((qt.min(1)<=bone.hi)&(bone.lo<=qt.max(1))).all(1);ids=np.flatnonzero(active);outside=len(qt)-len(ids);rt=rt[ids];qt=qt[ids];ids=cf[ids];visited=0;cert=outside;bad=set();unknown=set();maxsample=0.;maxbound=0.;maxdepth=0
 for level in range(24):
  if not len(ids):break
  visited+=len(ids)
  if visited>2000000:unknown.update(ids.tolist());break
  # outside checks on subdivided posed triangles
  outside2=np.any((qt.min(1)>bone.hi)|(qt.max(1)<bone.lo),1);cert+=int(outside2.sum());keep=~outside2;rt,qt,ids=rt[keep],qt[keep],ids[keep]
  if not len(ids):break
  a=rt.mean(1);b=qt.mean(1);ra=N(rt-a[:,None]).max(1);rb=N(qt-b[:,None]).max(1)
  dr=depth(bone,a);dq=depth(bone,b);extra=dq-dr;upper=dq+rb-np.maximum(dr-ra,0)+reserve
  maxsample=max(maxsample,float(extra.max(initial=0)));vb=extra>tol;bad.update(ids[vb].tolist());ok=(upper<=tol);cert+=int(ok.sum());maxbound=max(maxbound,float(upper[ok].max(initial=0)));keep=~(ok|vb);rt,qt,ids=rt[keep],qt[keep],ids[keep]
  if not len(ids):break
  maxdepth=level+1
  if level==23:unknown.update(ids.tolist());break
  edge=np.argmax(N(rt[:,[1,2,0]]-rt)+N(qt[:,[1,2,0]]-qt),axis=1);rt=split(rt,edge);qt=split(qt,edge);ids=np.repeat(ids,2)
 return {'outsideFaces':outside,'visitedCells':visited,'certifiedCells':cert,'maxSampleExtra':maxsample,'maxCertifiedUpper':maxbound,'maxDepth':maxdepth,'violationFaces':sorted(bad),'unresolvedFaces':sorted(unknown)}
out={'scope':__doc__,'candidateSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'changedFaces':len(cf),'boneCount':82,'poses':len(chosen),'rows':[],'releaseReady':False};o=Path('../stage/research/20261230-0530/ramp-whole-bone-seven0530.json')
for n,fn in bs.items():
 data=(AT/fn).read_bytes();rr=ids[fn[:-4]];assert H(data)==rr['sha256'];bone=Bone(fn,identity)
 # Reject nonclosed mesh for signed-depth certificate; do not silently ignore.
 ed=vtk.vtkFeatureEdges();ed.SetInputData(bone.poly);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0
 for i in chosen:
  k=str(float(A[i])).removesuffix('.0');r=rig[k].get(n,identity);bone.rot=Rotation.from_quat(r['q']);bone.p=np.array(r['p'])/s;bone.rest=np.array(r['rest'])/s;v=Z[i].astype(float)/s;qt=bone.back(v[ff].reshape(-1,3)).reshape(-1,3,3)
  if closed:rr=audit(bone,rest,qt)
  else:rr={'outsideFaces':0,'visitedCells':0,'certifiedCells':0,'maxSampleExtra':0,'maxCertifiedUpper':0,'maxDepth':0,'violationFaces':[],'unresolvedFaces':cf.tolist()}
  out['rows'].append({'bone':n,'angle':float(A[i]),'closed':closed,**rr})
 print(n,'closed',closed,'viol',sum(len(x['violationFaces'])for x in out['rows']if x['bone']==n),'unresolved',sum(len(x['unresolvedFaces'])for x in out['rows']if x['bone']==n),flush=True);o.write_text(json.dumps(out,indent=2))
out['complete']=len(out['rows'])==82*len(chosen);out['summary']={'violations':sum(len(r['violationFaces'])for r in out['rows']),'unresolved':sum(len(r['unresolvedFaces'])for r in out['rows']),'maxCertifiedUpperMm':max(r['maxCertifiedUpper']for r in out['rows']),'visitedCells':sum(r['visitedCells']for r in out['rows'])};o.write_text(json.dumps(out,indent=2));print(out['summary'],flush=True)
