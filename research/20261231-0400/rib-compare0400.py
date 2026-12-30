"""Independent full R1/R2 source-relative sampled contact identities,
original high candidate vs retained partial curl corrections. No
source-relative threshold changed; whole-triangle and continuous pending."""
from pathlib import Path
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
D=Path('work0330');A=D/'payload';O=Path('work0400/results');S=.00555;X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);C=np.fromfile(A/'trap-owner.u8','u1');tags=['local-curl-0.8','ribcurl-9-4','ribcurl-12-4','ribcurl-cut-12-4'];V=[np.fromfile(D/'results'/f'{t}-135.f32','<f4').reshape(-1,3).astype(float)/S for t in tags];sample=lambda Z:np.concatenate([Z,Z[E].mean(1),Z[F].mean(1)]);src=sample(X);P=[sample(v)for v in V];import re
html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={x['id']:x for x in atlas['verified']};rows=[]
for k in ('R1','R2'):
 p=next(q for q in man if q['id']==k);f=Path('/tmp/atlas0530')/p['file'];assert hashlib.sha256(f.read_bytes()).hexdigest()==ids[p['file'][:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(f));r.Update();b=r.GetOutput();z=vtk_to_numpy(b.GetPoints().GetData()).astype(float);z=np.c_[-(z[:,0]+14),1.70/S+z[:,2]-1341,z[:,1]+72+.08/S];lo=z.min(0);hi=z.max(0);b.GetPoints().SetData(numpy_to_vtk(z,deep=True));b.Modified();sd=vtk.vtkImplicitPolyDataDistance();sd.SetInput(b)
 def depth(q):
  m=((q>=lo)&(q<=hi)).all(1);d=np.zeros(len(q));d[m]=np.maximum(-np.array([sd.EvaluateFunction(v)for v in q[m]]),0);return d
 d0=depth(src);old=depth(P[0])-d0
 for tag,y in zip(tags,P):
  d=depth(y)-d0;new=(old<=.1)&(d>.1);worse=d>np.maximum(old,.1)+1e-6;row={'bone':k,'tag':tag,'bad':int((d>.1).sum()),'newAbovePoint1':int(new.sum()),'worseThanBaseline':int(worse.sum()),'recovered':int(((old>.1)&(d<=.1)).sum()),'maxExtraMm':float(d.max(initial=0)),'sumDeficit':float(np.maximum(d-.1,0).sum()),'badVertexCount':int((d[:len(X)]>.1).sum()),'allBadSamples':np.flatnonzero(d>.1).tolist()};rows.append(row);print({k:v for k,v in row.items()if k!='allBadSamples'},flush=True)
(O/'rib-compare0400.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'sampleCount':len(src),'releaseReady':False},indent=2))
