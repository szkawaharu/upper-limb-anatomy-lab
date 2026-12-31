"""Select original-vertex source guard witnesses for group7 at actual135°.
Based on independently verified exact material/mono, but prior bone-failing
endpoint results are diagnostic only. Use source coordinate and source
signed reserve, never failed field as new initial geometry. Full conforming
and reciprocal checks remain mandatory."""
import numpy as np,json,hashlib,importlib.util,vtk,re
from pathlib import Path
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;O=Path('../grid0700')
a=O/'component135-checkpoint-g7-fixed-h6-p110-r0.5-m0.01.npz';b=O/'guarded135-checkpoint-g7-slide-h6-p110-r0.5-m0.01.npz';A=np.load(a);B=np.load(b);assert np.array_equal(A['sourceIndices'],B['sourceIndices']);I=A['sourceIndices']
for p,z in [(a,A),(b,B)]:
 r=json.load(open(p.with_suffix('.json')));assert H(z['position'].tobytes())==r['positionSHA'];assert json.load(open(p.with_name(p.stem+'-exact-material.json')))['allPassed'] and json.load(open(p.with_name(p.stem+'-exact-monotone.json')))['allPassed']
sp=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(sp);sp.loader.exec_module(g);X=g.X[I];P=A['position'].astype(float)/S;Q=B['position'].astype(float)/S;rig=g.rigs[135]
ndspec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(ndspec);ndspec.loader.exec_module(nd)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={x['id']:x for x in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));ids={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};ids.update({q['id']:q['file']for q in mm});assert len(ids)==82
q=json.load(open(O/'g7-h6-original-audit0700/original-audit0700.json'));target=[r['bone']for r in q['rows']if max(r['fixed']['adverse'],r['slide']['adverse'])>0]
out=[]
for bone in target:
 fn=ids[bone];id=Path(fn).stem;p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ix[id]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();o=rd.GetOutput();assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4')
 rr=rig.get(bone);rot=Rotation.from_quat(rr['q'])if rr else Rotation.identity();bp=np.asarray(rr['p'])/S if rr else np.zeros(3);br=np.asarray(rr['rest'])/S if rr else np.zeros(3);pa=rot.inv().apply(P-bp)+br;pb=rot.inv().apply(Q-bp)+br;lo=V.min(0)-1;hi=V.max(0)+1;sel=np.flatnonzero(((pa>=lo)&(pa<=hi)).all(1)|((pb>=lo)&(pb<=hi)).all(1))
 with nd.Mesh(V,F)as M:ds,_,_,fs,_=M.query(X[sel],threads=2);da,_,_,fa,_=M.query(pa[sel],threads=2);db,_,_,fb,_=M.query(pb[sel],threads=2)
 reserve=np.maximum(-ds,0);severity=np.maximum(np.maximum(-da,0)-reserve,np.maximum(-db,0)-reserve);assert not np.any(((fs!=0)&(abs(ds)>1e-6))|((fa!=0)&(abs(da)>1e-6))|((fb!=0)&(abs(db)>1e-6)))
 near=np.flatnonzero(severity>.04);bins={}
 for i in near[np.argsort(-severity[near],kind='stable')]:
  k=tuple(np.floor(X[sel[i]]).astype(int));bins.setdefault(k,int(i))
 selected=np.array(sorted(bins.values()),int);rows=[dict(source=X[sel[i]].tolist(),globalSourceIndex=int(I[sel[i]]),sourceSigned=float(ds[i]),reserve=float(reserve[i]),priorFixedSigned=float(da[i]),priorSlideSigned=float(db[i]),maxPriorAdditional=float(severity[i]))for i in selected]
 out.append(dict(bone=bone,atlasID=id,sha256=ix[id]['sha256'],allCandidateSamples=len(sel),nearFailures=len(near),uniqueCells=len(selected),rows=rows))
 print(bone,len(near),len(selected),float(severity.max()),flush=True)
(O/'g7-original-forward-guard-witness0700.json').write_text(json.dumps(dict(scope=__doc__,angle=135,group=7,rows=out,releaseReady=False),indent=2))
