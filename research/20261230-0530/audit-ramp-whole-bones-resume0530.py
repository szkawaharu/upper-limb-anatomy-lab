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
# Resume only previously completed bones; exact prior result identity.
prior=json.load(open(o));assert prior['candidateSHA']==out['candidateSHA'];out['rows']=prior['rows'];finished={n for n in bs if sum(x['bone']==n for x in out['rows'])==len(chosen)};assert len(out['rows'])==len(finished)*len(chosen)
for n,fn in bs.items():
 if n in finished:continue
 data=(AT/fn).read_bytes();rr=ids[fn[:-4]];assert H(data)==rr['sha256'];assert hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==rr['gitBlobSha1']
 # Exact source STL coordinate AABB; for a disjoint posed triangle no
 # signed-distance/closed-manifold assumption is needed.
 num=int(np.frombuffer(data,'<u4',count=1,offset=80)[0]);dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);raw=np.frombuffer(data,dt,count=num,offset=84)['v'].reshape(-1,3).astype(float);vv=np.c_[-(raw[:,0]+14),1.70/s+raw[:,2]-1341,raw[:,1]+72+.08/s];lo=vv.min(0);hi=vv.max(0)
 bone=None;closed=None
 for i in chosen:
  k=str(float(A[i])).removesuffix('.0');r=rig[k].get(n,identity);rot=Rotation.from_quat(r['q']);pp=np.array(r['p'])/s;rest0=np.array(r['rest'])/s;v=Z[i].astype(float)/s;qt=(rot.inv().apply(v[ff].reshape(-1,3)-pp)+rest0).reshape(-1,3,3)
  overlap=((qt.min(1)<=hi)&(lo<=qt.max(1))).all(1);nn=int(overlap.sum())
  if not nn:rr={'outsideFaces':len(cf),'visitedCells':0,'certifiedCells':len(cf),'maxSampleExtra':0.,'maxCertifiedUpper':0.,'maxDepth':0,'violationFaces':[],'unresolvedFaces':[],'disjointExactAABB':True}
  else:
   if bone is None:
    bone=Bone(fn,identity);assert np.array_equal(bone.lo,lo) and np.array_equal(bone.hi,hi)
    ed=vtk.vtkFeatureEdges();ed.SetInputData(bone.poly);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0
   if closed:rr=audit(bone,rest,qt)
   else:rr={'outsideFaces':len(cf)-nn,'visitedCells':0,'certifiedCells':len(cf)-nn,'maxSampleExtra':0,'maxCertifiedUpper':0,'maxDepth':0,'violationFaces':[],'unresolvedFaces':cf[overlap].tolist()}
  out['rows'].append({'bone':n,'angle':float(A[i]),'closed':closed,**rr})
 print(n,'closed',closed,'viol',sum(len(x['violationFaces'])for x in out['rows']if x['bone']==n),'unresolved',sum(len(x['unresolvedFaces'])for x in out['rows']if x['bone']==n),flush=True);o.write_text(json.dumps(out,indent=2))
out['complete']=len(out['rows'])==82*len(chosen);out['summary']={'violations':sum(len(r['violationFaces'])for r in out['rows']),'unresolved':sum(len(r['unresolvedFaces'])for r in out['rows']),'maxCertifiedUpperMm':max(r['maxCertifiedUpper']for r in out['rows']),'visitedCells':sum(r['visitedCells']for r in out['rows'])};o.write_text(json.dumps(out,indent=2));print(out['summary'],flush=True)
