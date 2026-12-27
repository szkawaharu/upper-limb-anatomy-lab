"""Independent raw-atlas witness that immutable legacy falloff-zero lat
vertices can be inside moving scapula. Closed source STL topology and
multi-direction ray parity corroborate VTK signed distance. Source proximity
does not identify true anatomical attachment; no pin reassignment."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray,vtk_to_numpy
from scipy.spatial.transform import Rotation
W=P('recovery1227-2000/work');D=P('recovery1227-1800/work/dynamic-p90-lat-state1800');A=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas')
rec=json.load((D/'lat-state.json').open());sha=lambda b:hashlib.sha256(b).hexdigest();s=.00555
X=np.fromfile(D/rec['files']['rest']['name'],'<f4').reshape(-1,3).astype(float)/s;w=np.fromfile(D/rec['files']['weights']['name'],'<f4');fixed=w==0;ids=np.flatnonzero(fixed)
P0=np.fromfile(W/'lat-prov.positions.f64','<f8').reshape(-1,3);w0=np.fromfile(W/'lat-prov.weights.f32','<f4');assert np.array_equal(w,w0);assert np.array_equal((X*s).astype('<f4'),P0.astype('<f4'));dr=np.fromfile(W/'lat-prov.origin-sample-distance.f64','<f8');di=np.fromfile(W/'lat-prov.insertion-guide-distance.f64','<f8');prov=np.fromfile(W/'lat-prov.provenance.u8','u1');assert (prov[ids]==1).all()
rigp=P('recovery1226-1830/work/next90/1830-rig-plane90-90-dense.json');rig=json.load(rigp.open());R={r['elev']:r['bones']for r in rig['rows']if r['plane']==90}
def raw(path,expected=None):
 b=path.read_bytes();g=hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
 if expected:assert g==expected
 count=int(np.fromfile(path,'<u4',count=1,offset=80)[0]);dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);d=np.fromfile(path,dt,count=count,offset=84);assert len(b)==84+50*count
 Y,i=np.unique(d['v'].reshape(-1,3),axis=0,return_inverse=True);Y=Y.astype(float);V=np.c_[-(Y[:,0]+14),1.70/s+Y[:,2]-1341,.08/s+Y[:,1]+72];F=i.reshape(-1,3)
 return V,F,g
def poly(v,f):
 p=vtk.vtkPoints();p.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtkIdTypeArray(np.arange(0,3*len(f)+1,3,dtype=np.int64),deep=True),numpy_to_vtkIdTypeArray(np.ascontiguousarray(f.ravel(),dtype=np.int64),deep=True));q=vtk.vtkPolyData();q.SetPoints(p);q.SetPolys(cells);return q
V,F,sourceSHA=raw(A/'FMA13395.stl','0f8acdbc40243cd51c32b74b88c07ff943d874ea');E=F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2);U,ix,cnt=np.unique(np.sort(E,axis=1),axis=0,return_inverse=True,return_counts=True);bal=np.bincount(ix,weights=np.where(E[:,0]<E[:,1],1,-1));assert (cnt==2).all() and (bal==0).all()
P=poly(V,F);fn=vtk.vtkImplicitPolyDataDistance();fn.SetInput(P);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(P);loc.BuildLocator();lo=V.min(0);hi=V.max(0)
def signed(x):
 d=np.linalg.norm(np.maximum(np.maximum(lo-x,x-hi),0),axis=1);i=np.flatnonzero(d==0)
 if len(i):
  p=numpy_to_vtk(np.ascontiguousarray(x[i]),deep=True);o=vtk.vtkDoubleArray();o.SetNumberOfComponents(1);o.SetNumberOfTuples(len(i));fn.EvaluateFunction(p,o);d[i]=vtk_to_numpy(o)
 return d
tri=V[F];a=tri[:,0];u=tri[:,1]-a;v=tri[:,2]-a
def parity(p,d):
 d=np.asarray(d,float);d/=np.linalg.norm(d);h=np.cross(np.broadcast_to(d,v.shape),v);det=np.einsum('ij,ij->i',u,h);m=abs(det)>1e-12;iv=np.divide(1.,det,out=np.zeros_like(det),where=m);ss=p-a;U=np.einsum('ij,ij->i',ss,h)*iv;q=np.cross(ss,u);VV=q@d*iv;T=np.einsum('ij,ij->i',v,q)*iv;ok=m&(T>1e-9)&(U>=0)&(VV>=0)&(U+VV<=1)
 edge=ok&((U<1e-8)|(VV<1e-8)|(1-U-VV<1e-8));return dict(intersections=int(ok.sum()),grazing=int(edge.sum()),inside=bool(ok.sum()%2))
def detail(point):
 r=[parity(point,d)for d in ([1,.173,.293],[-.271,1,.419],[.359,-.517,1])];d=float(signed(point[None])[0]);q=[0.,0.,0.];cid=vtk.reference(0);sub=vtk.reference(0);ds=vtk.reference(0.);loc.FindClosestPoint(point.tolist(),q,cid,sub,ds)
 return dict(pointMm=point.tolist(),signedMm=d,closestTriangle=int(cid),closestDistanceMm=float(np.sqrt(ds.get())),rayParity=r,signConfirmed=all(x['grazing']==0 and x['inside']==(d<0)for x in r))
source=np.maximum(-signed(X[ids]),0);rows=[];union=set();witness=[]
for e in [0,45,70,80.5,81.5,82.5,85,90]:
 z=R[e]['scapula'];rot=Rotation.from_quat(z['q']);p=np.array(z['p'])/s;rest=np.array(z['rest'])/s;Y=rot.inv().apply(X[ids]-p)+rest;dep=np.maximum(-signed(Y),0);add=dep-source;b=np.flatnonzero(add>.1);ix=ids[b];union.update(map(int,ix));r=dict(angle=e,rawAdditionalCount=len(ix),maxAddedMm=float(add.max()),worstId=int(ids[np.argmax(add)]),conflictIds=ix.tolist(),noNearbyLegacyRibSample=int(np.isinf(dr[ix]).sum()),legacyRibSampleOver16=int((np.isfinite(dr[ix])&(dr[ix]>16)).sum()),allFalloffSaturation=bool((prov[ix]==1).all()));rows.append(r)
 if len(ix) and e in [45,81.5,90]:
  for k in sorted(set([int(ids[np.argmax(add)]),*map(int,ix[np.argsort(add[b])[-2:]])])):
   i=np.searchsorted(ids,k);witness.append(dict(angle=e,vertex=k,source=detail(X[k]),transformed=detail(Y[i]),legacyInsertionGuideMm=float(di[k]),legacyOriginSampleMm=None if not np.isfinite(dr[k]) else float(dr[k])))
 print(e,len(ix),r['maxAddedMm'],r['worstId'],r['noNearbyLegacyRibSample'],r['legacyRibSampleOver16'],flush=True)
assert all(x['source']['signConfirmed']and x['transformed']['signConfirmed']for x in witness)
# Unsigned source proximity for selected witness vertices and target pins:
# all R1–R12 rendered atlas rib surfaces, no ownership inference.
html=(A.parent/'compare-3d.html').read_text();start=html.index('const V57_MANIFEST=Object.freeze(')+len('const V57_MANIFEST=Object.freeze(');mf=json.JSONDecoder().raw_decode(html[start:])[0];sel=sorted(set([x['vertex']for x in witness]+[2177,20611,20629]));near={i:[]for i in sel}
for r in mf:
 if r['group']!='ribs':continue
 v,f,g=raw(A/r['file'],r['sha']);pd=poly(v,f);l=vtk.vtkStaticCellLocator();l.SetDataSet(pd);l.BuildLocator()
 for i in sel:
  q=[0.,0.,0.];cid=vtk.reference(0);sub=vtk.reference(0);ds=vtk.reference(0.);l.FindClosestPoint(X[i].tolist(),q,cid,sub,ds);near[i].append((float(np.sqrt(ds.get())),r['id']))
out=dict(scope=__doc__,sourceScapulaSHA=sourceSHA,sourceScapulaVertices=len(V),sourceScapulaFaces=len(F),closedOriented=True,fixedCount=len(ids),rigSHA=sha(rigp.read_bytes()),unionConflictVertices=len(union),rows=rows,witnesses=witness,nearestActualRibs=[dict(vertex=i,nearest=sorted(near[i])[:3])for i in sel],releaseReady=False);(W/'2000-lat-raw-fixed-contact-witness.json').write_text(json.dumps(out,indent=2));print('COMPLETE',len(union),len(witness),flush=True)
