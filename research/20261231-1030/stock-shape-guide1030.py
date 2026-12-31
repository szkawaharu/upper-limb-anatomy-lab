"""Soft same-source stock surface correspondence for visible shape guidance.
Nearest stock atlas triangle in source rest; interpolate its verified posed
three vertices using source barycentric weights. Stock shape is a guide
only: it is not clinical anatomy or a contact/volume pass."""
from pathlib import Path
import numpy as np,json,hashlib,vtk,time
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray
H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));R=Path('/tmp/stock-component1000');D=Path('../grid1000')
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);r=json.load(open(R/'receipt.json'));assert r['allPassed']
s=next(x for x in r['source']if x['id']=='v59Lat');p=next(x for x in r['poses']if x['angle']==90)
def rb(path,rec,dtype):
 b=(path/rec['name']).read_bytes();assert H(b)==rec['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
A=rb(R/'reference',s['files']['rest'],'<f4').astype(float)/S;G=rb(R/'reference',s['files']['faces'],'<u4');B=rb(R,p['files']['v59Lat'],'<f4').astype(float)/S
poly=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(A),deep=True));poly.SetPoints(pts);ca=vtk.vtkCellArray();ca.SetCells(len(G),numpy_to_vtkIdTypeArray(np.c_[np.full(len(G),3),G].astype(np.int64).ravel(),deep=True));poly.SetPolys(ca);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(poly);loc.BuildLocator()
cell=np.empty(len(X),int);near=np.empty_like(X);dist=np.empty(len(X));t=time.time()
for i,x in enumerate(X):
 v=[0.,0.,0.];c=vtk.reference(0);sub=vtk.reference(0);ds=vtk.reference(0.);loc.FindClosestPoint(x,v,c,sub,ds);cell[i]=int(c);near[i]=v;dist[i]=float(ds)**.5
T=A[G[cell]];U=T[:,1]-T[:,0];V=T[:,2]-T[:,0];W=near-T[:,0];dot=lambda x,y:np.einsum('ij,ij->i',x,y)
uu=dot(U,U);uv=dot(U,V);vv=dot(V,V);uw=dot(U,W);vw=dot(V,W);det=uu*vv-uv*uv;assert det.min()>0
b=(vv*uw-uv*vw)/det;c=(uu*vw-uv*uw)/det;w=np.c_[1-b-c,b,c];assert w.min()>-1e-7 and w.max()<1+1e-7
reconstructed=np.einsum('ij,ijk->ik',w,T);assert np.max(np.linalg.norm(reconstructed-near,axis=1))<1e-7
Y=np.einsum('ij,ijk->ik',w,B[G[cell]])
# Source triangle area-based weighting to avoid privileging oversampled patches.
XF=X[F];area=.5*np.linalg.norm(np.cross(XF[:,1]-XF[:,0],XF[:,2]-XF[:,0]),axis=1);weight=np.zeros(len(X));np.add.at(weight,F.ravel(),np.repeat(area/3,3));assert (weight>0).all()
f=D/'stock-shape-guide1030.npz';np.savez_compressed(f,target=Y,distance=dist,area=weight,triangle=cell,barycentric=w)
q={'scope':__doc__,'sourceVertices':len(X),'stockVertices':len(A),'stockPoseSHA':p['files']['v59Lat']['sha'],'stockRestSHA':s['files']['rest']['sha'],'stockFacesSHA':s['files']['faces']['sha'],'sourceSHA':M['files']['sourceFloat32']['sha256'],'sourceClosestMaxMm':float(dist.max()),'sourceClosestMedianMm':float(np.median(dist)),'countsWithinMm':{str(a):int((dist<=a).sum())for a in [.1,.25,.5,1.,2.]},'areaFractionWithinMm':{str(a):float(weight[dist<=a].sum()/weight.sum())for a in [.1,.25,.5,1.,2.]},'archiveSHA':H(f.read_bytes()),'seconds':time.time()-t,'releaseReady':False}
(Path('research/20261231-1030/stock-shape-guide1030.json')).write_text(json.dumps(q,indent=2));print(q)
