"""Source-only dense forward contact guide for fresh joined 7+8 sliding
optimization. Each selected source sample is tied to the exact 135°
joined field and original bone reserve. The rejected joined pose is
used ONLY to select adverse source points, not to seed a new solver.
Selected guides do not replace full reciprocal/bone/muscle tests."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,vtk,re,gzip,sys
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;G=Path('../grid0700');P=G/'lat135-g0-nested-mask0800-part';q=json.load(open(P/'receipt.json'));assert q['sourceGroups']==list(range(7)) and q['mode']=='fixed' and not q['edgeViolations'] and not q['areaViolations']
def rd(k,t,h,dim):
 b=(P/(k+'.bin')).read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,dim)
X=rd('source-mm','<f8','sourceMmSHA',3);A=rd('decoded','<f8','decodedSHA',3)/S;F=rd('faces','<u4','facesSHA',3);I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def samples(V):return np.vstack([V[I],V[E].mean(1),V[F].mean(1)])
src,posed=X[:q['sourceVertices']],A[:q['sourceVertices']];ndspec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(ndspec);ndspec.loader.exec_module(nd)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={x['id']:x for x in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({r['id']:r['file']for r in mm});rig=next(r['meta']['bones']for r in json.load(open('/tmp/stock-broad0300/receipt.json'))['poses']if r['angle']==135)
out=[]
for bone in bones:
 fn=bones[bone];id=Path(fn).stem;p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ix[id]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];K=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4')
 r=rig.get(bone);rot=Rotation.from_quat(r['q'])if r else Rotation.identity();a=np.array(r['rest'])/S if r else np.zeros(3);b=np.array(r['p'])/S if r else np.zeros(3);pa=rot.inv().apply(posed-b)+a
 lo=V.min(0)-1;hi=V.max(0)+1;sel=np.flatnonzero(((pa>=lo)&(pa<=hi)).all(1))
 if not len(sel):continue
 with nd.Mesh(V,K)as M:
  ds,_,_,fs,_=M.query(src[sel],threads=2);da,_,_,fa,_=M.query(pa[sel],threads=2)
 reserve=np.maximum(-ds,0);severity=np.maximum(-da,0)-reserve;unc=((fs!=0)&(abs(ds)>1e-6))|((fa!=0)&(abs(da)>1e-6));assert not unc.any()
 select=np.flatnonzero(severity>.04);bins={}
 for i in select[np.argsort(-severity[select],kind='stable')]:
  k=tuple(np.floor(src[sel[i]]/.75).astype(int));bins.setdefault(k,int(i))
 j=np.array(sorted(bins.values()),int)
 rows=[dict(source=src[sel[i]].tolist(),sourceSigned=float(ds[i]),reserve=float(reserve[i]),priorSlideSigned=float(da[i]),maxPriorAdditional=float(severity[i]),sourceSampleId=int(sel[i]))for i in j]
 out.append(dict(bone=bone,atlasID=id,sha256=ix[id]['sha256'],allCandidateSamples=len(sel),nearFailures=len(select),adverse010=int((severity>.1+1e-6).sum()),uniqueCells=len(j),rows=rows))
 print(bone,len(sel),len(select),len(j),float(severity.max(initial=0)),flush=True)
 data=dict(scope=__doc__+' Original vertices only; not dense full surface.',sourceGroups=list(range(7)),group=0,mode='common',angle=135,fieldSHA=q['fieldSHA'],sourceMmSHA=q['sourceMmSHA'],sourceFacesSHA=q['facesSHA'],rows=out,releaseReady=False)
 (G/'g0-actual-vertex-guide0830.json').write_text(json.dumps(data,indent=2))
