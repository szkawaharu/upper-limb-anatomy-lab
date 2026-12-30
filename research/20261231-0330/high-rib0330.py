"""Map high-angle source-relative rib depth excess to original native trap
owners and source areas; sample only, no clinical conclusion."""
from pathlib import Path
import numpy as np,json,re,hashlib
import vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
D=Path('work0330');A=D/'payload';O=D/'results';S=.00555;X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);Y=np.fromfile(O/'local-curl-0.8-135.f32','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);C=np.fromfile(A/'trap-owner.u8','u1');html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={x['id']:x for x in atlas['verified']};E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);sample=lambda V:np.concatenate([V,V[E].mean(1),V[F].mean(1)]);owner=np.r_[C==0,(C[E]==0).any(1),(C[F]==0).any(1)];X0=sample(X);Y0=sample(Y);rows=[]
for name in ('R1','R2'):
 p=next(q for q in man if q['id']==name);f=Path('/tmp/atlas0530')/p['file'];assert hashlib.sha256(f.read_bytes()).hexdigest()==ids[p['file'][:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(f));r.Update();b=r.GetOutput();z=vtk_to_numpy(b.GetPoints().GetData()).astype(float);z=np.c_[-(z[:,0]+14),1.70/S+z[:,2]-1341,z[:,1]+72+.08/S];lo=z.min(0);hi=z.max(0);b.GetPoints().SetData(numpy_to_vtk(z,deep=True));b.Modified();sd=vtk.vtkImplicitPolyDataDistance();sd.SetInput(b)
 def depth(q):
  sel=((q>=lo)&(q<=hi)).all(1);o=np.zeros(len(q));o[sel]=np.maximum(-np.array([sd.EvaluateFunction(v)for v in q[sel]]),0);return o
 d=depth(Y0)-depth(X0);bad=np.flatnonzero(d>.1);bv=bad[bad<len(X)];row={'bone':name,'sourceRelativeBadSamples':len(bad),'fullyProtectedBadSamples':int((~owner[bad]).sum()),'badVertices':len(bv),'protectedBadVertices':int((C[bv]!=0).sum()),'maxAdditionalMm':float(d.max()),'badVertexOwnerCounts':{str(k):int((C[bv]==k).sum())for k in (0,1,2)},'posedAABBOfBadVertexMm':[Y[bv].min(0).tolist(),Y[bv].max(0).tolist()]if len(bv)else None,'sourceAABBOfBadVertexMm':[X[bv].min(0).tolist(),X[bv].max(0).tolist()]if len(bv)else None,'badVertexIDs':bv.tolist()};rows.append(row);print({k:v for k,v in row.items()if k!='badVertexIDs'},flush=True)
(O/'high-rib0330.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
