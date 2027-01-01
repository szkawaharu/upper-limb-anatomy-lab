"""Project only the independent visible stock-comparator soft targets
against measured scapula/humerus source-relative depth. This is a
target feasibility diagnostic, not a solved anatomical mesh. All raw
material coordinates and true attachments are unchanged."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,importlib.util,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
Q=Path('research/20270101-1100');R=Path('/tmp/stock-midpoint0030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
b=(Q/'posterior-native-contour-guides1100.json.gz').read_bytes();a=json.loads(gzip.decompress(b));assert H(b)==json.load(open(Q/'posterior-native-contour1100.json'))['archiveSHA'];X=np.array([r['sourceMm']for r in a]);T=np.array([r['sameRawBaryStockMm']for r in a]);assert not any(r['allOwner']for r in a)
sr=json.load(open(R/'receipt.json'));rig=next(x for x in sr['poses']if x['angle']==135)['meta']['bones'];ix={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd);neigh=[]
for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl')]:
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ix[p.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);B=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);r=rig[k];rot=Rotation.from_quat(r['q']);bp=np.asarray(r['p'])/S;br=np.asarray(r['rest'])/S;M=nd.Mesh(B,F);d,_,_,fl,_=M.query(X,threads=3);assert not np.any((fl!=0)&(abs(d)>1e-6));neigh.append((k,B,F,rot,bp,br,M,np.maximum(-d,0)))
def signed(Y,row):
 k,B,F,rot,bp,br,M,res=row;Z=rot.inv().apply(Y-bp)+br;d,fi,bc,fl,_=M.query(Z,threads=3);bad=(fl!=0)&(abs(d)>1e-6);p=np.einsum('ij,ijk->ik',bc,B[F[fi]]);v=Z-p;L=np.linalg.norm(v,axis=1);gr=rot.apply(v/np.maximum(L[:,None],1e-20)*np.sign(d)[:,None]);return np.maximum(-d,0)-res,bad,gr
Y=T.copy();initial=[signed(T,r) for r in neigh];history=[]
for it in range(12):
 for r in neigh:
  ex,bad,gr=signed(Y,r);sel=(ex>.05)&~bad;Y[sel]+=gr[sel]*(ex[sel]-.025)[:,None]
 e=[signed(Y,r) for r in neigh];n=sum(int((x[0]>.1).sum())for x in e);history.append(dict(it=it+1,overP1=n,uncertain=sum(int(x[1].sum())for x in e)))
 if n==0:break
end=[signed(Y,r)for r in neigh];rows=[]
for k in ['v60DeltMid','v60DeltPost']:
 sel=np.array([r['muscle']==k for r in a]);shift=np.linalg.norm(Y[sel]-T[sel],axis=1)
 for j,r in enumerate(neigh):
  rows.append(dict(muscle=k,bone=r[0],points=int(sel.sum()),initialStockExtraOverP1=int((initial[j][0][sel]>.1).sum()),finalTargetExtraOverP1=int((end[j][0][sel]>.1).sum()),maxInitialExtraMm=float(initial[j][0][sel].max(initial=0)),maxFinalExtraMm=float(end[j][0][sel].max(initial=0)),maxProjectionShiftMm=float(shift.max(initial=0)),medianProjectionShiftMm=float(np.median(shift)),uncertainBefore=int(initial[j][1][sel].sum()),uncertainAfter=int(end[j][1][sel].sum())))
for i,r in enumerate(a):r.update(projectedSoftTargetMm=Y[i].tolist(),initialExtraMm={neigh[j][0]:float(initial[j][0][i])for j in range(len(neigh))},finalExtraMm={neigh[j][0]:float(end[j][0][i])for j in range(len(neigh))},projectionReliable=not any(initial[j][1][i]or end[j][1][i]for j in range(len(neigh))))
out=gzip.compress(json.dumps(a,separators=(',',':')).encode(),mtime=0);(Q/'contour-target-bone-projected1100.json.gz').write_bytes(out);z=dict(scope=__doc__,rows=rows,totalPoints=len(a),sourceGuideSHA=H(b),projectedArchiveSHA=H(out),history=history,releaseReady=False);(Q/'contour-target-bone-projected1100.json').write_text(json.dumps(z,indent=2));print(z)
for *_,M,res in neigh:M.close()
