"""Source-linked reciprocal bone→LAT guide, measured 135° joined slide
rejected endpoint. Select source material points through exact
conforming-child parent/barycentric witness and original bone sample.
The rejected field is used ONLY as a diagnostic to find nearest
source points and outward directions, never as a solver seed.
A transported local halfspace is a proxy, not a full signed-distance
or contact guarantee; all dense reciprocal and forward checks remain."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,re,vtk,sys,gzip
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;G=Path('../grid0700');P=G/'joined78-135-checkpoint-slide-h6-p110-r0.5-m0.01-part';q=json.load(open(P/'receipt.json'));assert q['sourceGroups']==[7,8] and q['mode']=='slide' and not q['edgeViolations']and not q['areaViolations']
def rd(k,t,h,dim):
 b=(P/(k+'.bin')).read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,dim)
X=rd('source-mm','<f8','sourceMmSHA',3);A=rd('decoded','<f8','decodedSHA',3)/S;F=rd('faces','<u4','facesSHA',3);parents=rd('parents','<u4','globalParentsSHA',1).ravel()
ndspec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(ndspec);ndspec.loader.exec_module(nd)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={x['id']:x for x in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({r['id']:r['file']for r in mm});rig=next(r['meta']['bones']for r in json.load(open('/tmp/stock-broad0300/receipt.json'))['poses']if r['angle']==135)
def samples(V,F):
 I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return np.vstack([V[I],V[E].mean(1),V[F].mean(1)])
lo=A.min(0)-1;hi=A.max(0)+1;out=[]
with nd.Mesh(X,F) as source,nd.Mesh(A,F) as posed:
 for bone in sys.argv[1:]:
  fn=bones[bone];id=Path(fn).stem;p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ix[id]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];K=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4')
  r=rig.get(bone);rot=Rotation.from_quat(r['q'])if r else Rotation.identity();a=np.array(r['rest'])/S if r else np.zeros(3);b=np.array(r['p'])/S if r else np.zeros(3);Z=rot.apply(V-a)+b;J=np.flatnonzero(((Z[K].min(1)<=hi)&(Z[K].max(1)>=lo)).all(1));src=samples(V,K[J]);dst=samples(Z,K[J]);sel=np.flatnonzero(((dst>=lo)&(dst<=hi)).all(1));src=src[sel];dst=dst[sel]
  ds,fs,bs,fls,_=source.query(src,threads=2);dp,fp,bp,flp,_=posed.query(dst,threads=2)
  reserve=np.maximum(-ds,0);severity=np.maximum(-dp,0)-reserve;unc=((fls!=0)&(abs(ds)>1e-6))|((flp!=0)&(abs(dp)>1e-6));assert not unc.any()
  # exact actual forward/reciprocal source sample count already in receipt.
  pick=np.flatnonzero(severity>.04);bins={}
  for i in pick[np.argsort(-severity[pick],kind='stable')]:
   k=tuple(np.floor(src[i]/.75).astype(int));bins.setdefault(k,int(i))
  I=np.array(sorted(bins.values()),int);rows=[]
  if len(I):
   T=F[fp[I]];B=bp[I];assert np.max(abs(B.sum(1)-1))<1e-7 and np.min(B)>-1e-7
   P0=np.einsum('ij,ijk->ik',B,X[T]);P1=np.einsum('ij,ijk->ik',B,A[T]);v=P1-dst[I];lenv=np.linalg.norm(v,axis=1);assert np.max(abs(lenv+dp[I]))<2e-5 and np.all(dp[I]<0)
   n1=v/lenv[:,None];n0=rot.inv().apply(n1);pr0=np.einsum('ij,ij->i',P0-src[I],n0)
   for j,i in enumerate(I):
    rows.append(dict(source=P0[j].tolist(),sourceParent=int(parents[fp[i]]),childFace=int(fp[i]),sourceBarycentric=B[j].tolist(),boneSource=src[i].tolist(),boneSourceSigned=float(ds[i]),priorPoseSigned=float(dp[i]),sourceReserve=float(reserve[i]),sourceNormal=n0[j].tolist(),neutralProjectionMm=float(pr0[j]),priorAdditionalMm=float(severity[i])))
  out.append(dict(bone=bone,atlasID=id,sha256=ix[id]['sha256'],allCandidateSamples=len(sel),nearFailures=len(pick),adverse010=int((severity>.1+1e-6).sum()),uniqueCells=len(I),rows=rows))
  print(bone,len(sel),len(pick),len(I),float(severity.max(initial=0)),flush=True)
  data=dict(scope=__doc__,sourceGroups=[7,8],group=7,mode='slide',angle=135,fieldSHA=q['fieldSHA'],sourceMmSHA=q['sourceMmSHA'],decodedSHA=q['decodedSHA'],sourceFacesSHA=q['facesSHA'],rows=out,releaseReady=False)
  (G/'joined-slide-reciprocal-guide0800.json').write_text(json.dumps(data,indent=2))
