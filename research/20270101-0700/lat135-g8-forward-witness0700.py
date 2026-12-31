"""Source-relative candidate-independent forward contact witness selection
from exact paired group8 trial failures at 135°. Their source coordinates
are used only as new guard evidence in fresh optimization, NOT failed
fields as initial geometry. Preserve original signed-depth reserve.
No reciprocal/full contact/clinical release claim."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();O=Path('../grid0700');P=O/'component135-checkpoint-g8-fixed-h6-p110-r0.6-m0.01-part';Q=O/'guarded135-checkpoint-g8-slide-h6-p110-r0.7-m0.01-part'
def part(D):
 r=json.load(open(D/'receipt.json'))
 def read(k,t,h,d):
  b=(D/(k+'.bin')).read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,d)
 return read('source-mm','<f8','sourceMmSHA',3),read('decoded','<f8','decodedSHA',3)/S,read('faces','<u4','facesSHA',3)
X,A,F=part(P);x,B,f=part(Q);assert np.array_equal(X,x)and np.array_equal(F,f)
def samples(V,F):
 I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return np.vstack([V[I],V[E].mean(1),V[F].mean(1)])
src,pa,pb=map(lambda v:samples(v,F),[X,A,B]);ndspec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(ndspec);ndspec.loader.exec_module(nd)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={q['id']:q for q in atlas['verified']};rig=next(q['meta']['bones']for q in json.load(open('/tmp/stock-broad0300/receipt.json'))['poses']if q['angle']==135)
out=[]
for bone,id in [('scapula','FMA13395'),('humerus','FMA23130')]:
 p=Path('/tmp/atlas0530')/(id+'.stl');assert H(p.read_bytes())==ix[id]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];K=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4')
 r=rig[bone];rot=Rotation.from_quat(r['q']);a=np.array(r['rest'])/S;b=np.array(r['p'])/S;pa0=rot.inv().apply(pa-b)+a;pb0=rot.inv().apply(pb-b)+a
 lo=V.min(0)-1;hi=V.max(0)+1;sel=np.flatnonzero(((pa0>=lo)&(pa0<=hi)).all(1)|((pb0>=lo)&(pb0<=hi)).all(1))
 with nd.Mesh(V,K)as M:
  ds,_,_,fs,_=M.query(src[sel],threads=3);da,_,_,fa,_=M.query(pa0[sel],threads=3);db,_,_,fb,_=M.query(pb0[sel],threads=3)
 reserve=np.maximum(-ds,0);severity=np.maximum(np.maximum(-da,0)-reserve,np.maximum(-db,0)-reserve)
 assert not np.any(((fs!=0)&(abs(ds)>1e-6))|((fa!=0)&(abs(da)>1e-6))|((fb!=0)&(abs(db)>1e-6)))
 # retain all positive near-failure spatial cells (0.5mm), highest excess representative
 selected=np.flatnonzero(severity>.04);bins={}
 for i in selected[np.argsort(-severity[selected],kind='stable')]:
  k=tuple(np.floor(src[sel[i]]/.5).astype(int));bins.setdefault(k,int(i))
 I=np.array(sorted(bins.values()),int)
 rows=[dict(source=src[sel[i]].tolist(),sourceSigned=float(ds[i]),reserve=float(reserve[i]),priorFixedSigned=float(da[i]),priorSlideSigned=float(db[i]),maxPriorAdditional=float(severity[i]))for i in I]
 out.append(dict(bone=bone,atlasID=id,sha256=ix[id]['sha256'],allCandidateSamples=len(sel),nearFailures=len(selected),uniqueCells=len(I),rows=rows))
 print(bone,len(sel),len(selected),len(I),float(severity.max()),flush=True)
(O/'g8-forward-guard-witness0700.json').write_text(json.dumps(dict(scope=__doc__,group=8,angle=135,rows=out,releaseReady=False),indent=2))
