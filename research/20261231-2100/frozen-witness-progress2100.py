"""Independent numerical signed-depth recheck of all original 115 frozen
middle humerus witnesses in diagnostic candidates. Source owner groups
unchanged; bone/full-surface gates distinct."""
from pathlib import Path
import numpy as np,json,sys,hashlib,importlib.util,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid2100');R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
w=json.load(open(G/'mid-frozen-bone-witness2100.json'))['witness'];ix=np.array([a['localIndex']for a in w]);X=np.array([a['sourceMm']for a in w]);old=np.array([a['excessMm']for a in w]);assert len(ix)==115 and np.all(old>.1)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={r['id']:r for r in atlas['verified']};p=Path('/tmp/atlas0530/FMA23130.stl');assert H(p.read_bytes())==idmap[p.stem]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();a=rd.GetOutput();v=vtk_to_numpy(a.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a)
q=next(a['meta']['bones']['humerus']for a in json.load(open(R/'receipt.json'))['poses']if a['angle']==135);rot=Rotation.from_quat(q['q']);bp=np.array(q['p'])/S;br=np.array(q['rest'])/S
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd);M=nd.Mesh(V,F)
ds,_,_,fs,_=M.query(X,threads=4);rows=[]
for t in sys.argv[1:]:
 z=np.fromfile(D/(t+'-parts')/'v60DeltMid-decoded.bin','<f8').reshape(-1,3)/S;src=np.fromfile(D/(t+'-parts')/'v60DeltMid-source-mm.bin','<f8').reshape(-1,3);assert np.array_equal(src[ix],X);yb=rot.inv().apply(z[ix]-bp)+br;d,_,_,fl,_=M.query(yb,threads=4);assert not np.any(((fl!=0)&(np.abs(d)>1e-6))|((fs!=0)&(np.abs(ds)>1e-6)));dep=np.maximum(-d,0)-np.maximum(-ds,0);row=dict(tag=t,stillAdverse=int((dep>.1).sum()),resolved=int((dep<=.1).sum()),maxExtraMm=float(dep.max()),meanExtraMm=float(dep.mean()),improved=int((dep<old-1e-6).sum()),worse=int((dep>old+1e-6).sum()));rows.append(row);print(row)
M.close();(G/'frozen-witness-progress2100.json').write_text(json.dumps(dict(scope=__doc__,originalCount=len(ix),originalMax=float(old.max()),originalMean=float(old.mean()),rows=rows,releaseReady=False),indent=2))
