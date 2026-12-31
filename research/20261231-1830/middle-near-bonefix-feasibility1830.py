"""One-dimensional local witness/bone and newly crossed lower-parent
comparison for candidate backtrack. Exact final full-body gates separate."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util
from fractions import Fraction as Q
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');R=Path('/tmp/stock-component1000');S=.00555;s='middle-high-a135-h4-1830-nestedguard-localbone1830-dense2-near1830';t=s+'-bonefix1830'
src=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(src[src.index('def add('):src.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
e=lambda v:tuple(Q.from_float(float(x))for x in v)
A=np.fromfile(D/(s+'-part')/'middle-decoded.bin','<f8').reshape(-1,3);B=np.fromfile(D/(t+'-part')/'middle-decoded.bin','<f8').reshape(-1,3);F=np.fromfile(D/(t+'-part')/'middle-faces.bin','<u4').reshape(-1,3);ix=F[45279]
q=json.load(open(R/'receipt.json'));p=next(x for x in q['poses']if x['angle']==135);r=next(x for x in q['source']if x['id']=='v59TrapLower');V=np.fromfile(R/p['files'][r['id']]['name'],'<f4').reshape(-1,3);F0=np.fromfile(R/'reference'/r['files']['faces']['name'],'<u4').reshape(-1,3);U=[e(v)for v in V[F0[110]]]
# Actual witness is exact conforming vertex. Use validated decoded arrays.
X=np.fromfile(D/(t+'-part')/'middle-source-mm.bin','<f8').reshape(-1,3);W=np.array([118.20721006823015,311.31493683841205,62.207210068230154]);j=int(np.linalg.norm(X-W,axis=1).argmin());assert np.linalg.norm(X[j]-W)<1e-12
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd);rd=vtk.vtkSTLReader();rd.SetFileName('/tmp/atlas0530/FMA13395.stl');rd.Update();poly=rd.GetOutput();v=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(poly.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');b=p['meta']['bones']['scapula'];rot=Rotation.from_quat(b['q']);rows=[]
with nd.Mesh(v,f)as M:
 d0=float(np.maximum(-M.query(W[None],threads=1)[0],0)[0])
 for a in np.arange(0,1.0001,.025):
  v=A[ix]+a*(B[ix]-A[ix]);contact=classifyQ([e(z)for z in v],U)[0]
  yy=(A[j]+a*(B[j]-A[j]))/S;local=rot.inv().apply(yy-np.asarray(b['p'])/S)+np.asarray(b['rest'])/S;ds=float(np.maximum(-M.query(local[None],threads=1)[0],0)[0])-d0
  rows.append(dict(alpha=float(a),depthExtraMm=ds,contact=contact))
print([x for x in rows if x['depthExtraMm']<=.1 and x['contact']=='separated'],flush=True)
(Path('research/20261231-1830')/'middle-near-bonefix-feasibility1830.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
