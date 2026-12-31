"""Diagnostic same-source original vertex bone distances, raw-lift stock guide vs chart at measured135.
Every 82 bones considered, forward only; not full surface or reciprocal. Source reserve unchanged."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,vtk,re
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
S=.00555;P=Path('../grid0830/serratus');C=Path('../grid0830/serratus135-cpp');D=Path('research/20270101-0830');H=lambda b:hashlib.sha256(b).hexdigest()
src=np.fromfile(P/'canonicalSourceMm.bin','<f8').reshape(-1,3);N=len(src);chart=np.fromfile(C/'mapped-decoded.bin','<f8').reshape(-1,3)[:N]/S;guide=np.fromfile(P/'guideWorld.bin','<f8').reshape(-1,3)/S
ndspec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(ndspec);ndspec.loader.exec_module(nd)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={x['id']:x for x in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({r['id']:r['file']for r in mm});rig=next(r['meta']['bones']for r in json.load(open('/tmp/stock-broad0300/receipt.json'))['poses']if r['angle']==135)
rows=[]
for bone,fn in bones.items():
 id=Path(fn).stem;p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ix[id]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];K=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4')
 r=rig.get(bone);rot=Rotation.from_quat(r['q'])if r else Rotation.identity();a=np.array(r['rest'])/S if r else np.zeros(3);b=np.array(r['p'])/S if r else np.zeros(3)
 def transform(t):return rot.inv().apply(t-b)+a
 Y,Z=transform(chart),transform(guide);lo=V.min(0)-1;hi=V.max(0)+1;sel=np.flatnonzero((((Y>=lo)&(Y<=hi)).all(1)|((Z>=lo)&(Z<=hi)).all(1)))
 q={'bone':bone,'sameOriginalVertices':len(sel)}
 if len(sel):
  with nd.Mesh(V,K)as M:
   ds,_,_,fs,_=M.query(src[sel],threads=2);reserve=np.maximum(-ds,0)
   for mode,t in [('chart',Y),('guide',Z)]:
    d,_,_,f,_=M.query(t[sel],threads=2);severity=np.maximum(-d,0)-reserve;unc=((fs!=0)&(abs(ds)>1e-6))|((f!=0)&(abs(d)>1e-6));q[mode]={'adverse010':int(np.count_nonzero(severity>.100001)),'uncertain':int(unc.sum()),'maxAdditionalDepthMm':float(severity.max(initial=0))}
 else:
  for mode in ['chart','guide']:q[mode]={'adverse010':0,'uncertain':0,'maxAdditionalDepthMm':0}
 rows.append(q);print(q,flush=True)
r={'scope':__doc__,'bones':len(rows),'originalVertices':N,'rows':rows,'totals':{m:{'adverse010':sum(q[m]['adverse010']for q in rows),'uncertain':sum(q[m]['uncertain']for q in rows),'maxAdditionalDepthMm':max(q[m]['maxAdditionalDepthMm']for q in rows)}for m in ['chart','guide']},'releaseReady':False}
(D/'serratus135-vertex-bones0830.json').write_text(json.dumps(r,indent=2));print(r['totals'])
