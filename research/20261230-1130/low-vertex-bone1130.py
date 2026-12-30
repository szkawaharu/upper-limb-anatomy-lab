"""Fast exact-signed-distance vertex diagnostics, not face/continuous proof.
All 82 pinned atlas bone surfaces, exact source and current low rig."""
from pathlib import Path
import numpy as np,json,hashlib,sys,re,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
R=Path('research');D=Path('../../work1130/results');P=Path('/tmp/native-lat-field0200');S=s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);AT=Path('/tmp/atlas0530')
m=json.load(open(P/'manifest.json'));a=m['files']['sourceFloat32'];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];X=np.frombuffer(b,a['dtype']).reshape(a['shape']).astype(float)/S;p=D/sys.argv[1];ang=float(sys.argv[2]);V=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/S;assert V.shape==X.shape
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};assert atlas['allPassed']
bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones.update({r['id']:r['file']for r in man});assert len(bones)==82
rig=json.load(open(Path('../../work1100/results/rig-low-partial1100.json')))[f'{ang:g}'];identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
def sd(b,pts):
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(pts));b.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(pts),deep=False),u);return vtk_to_numpy(u).copy()
rows=[]
for name,fn in bones.items():
 data=(AT/fn).read_bytes();assert H(data)==ids0[fn[:-4]]['sha256'];bone=Bone(fn,rig.get(name,identity));new=bone.back(V);sel=((new>=bone.lo-1)&(new<=bone.hi+1)).all(1);ids=np.flatnonzero(sel)
 if len(ids):
  oldD=sd(bone,X[ids]);newD=sd(bone,new[ids]);dif=np.maximum(-newD,0)-np.maximum(-oldD,0);bad=ids[dif>.1];row={'bone':name,'sampleVertices':len(ids),'worse':len(bad),'maxAdditionalMm':float(dif.max(initial=0)),'badIDs':bad.tolist()}
 else:row={'bone':name,'sampleVertices':0,'worse':0,'maxAdditionalMm':0,'badIDs':[]}
 rows.append(row)
 if row['worse']:print(name,row['worse'],row['maxAdditionalMm'],flush=True)
(D/(p.stem+'-vertex-bone1130.json')).write_text(json.dumps({'scope':__doc__,'candidateSHA':H(p.read_bytes()),'angle':ang,'rows':rows,'releaseReady':False},indent=2));print('complete',sum(r['worse']for r in rows),flush=True)
