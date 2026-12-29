"""Diagnostic of one closed pectoralis-major principal volume from the three
original labelled subdivisions. Preserve all original materials/attachments
as inputs; never adopt a union unless exact pin embedding, labels and boundary
geometry are verified. Minor source components are explicitly not discarded.
"""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
import manifold3d as md
O=P('test-results/v077-pec-union-witness1330');O.mkdir(parents=True,exist_ok=True)
A=next(x.parent for x in P('/tmp/pecraw1130').rglob('receipt.json'))
names=['v60PecStern','v60PecAbd','v60PecClav'];parts=[];data=[]
def vol(P,F):
 q=P-P.mean(0);return float(np.einsum('ij,ij->i',q[F[:,0]],np.cross(q[F[:,1]],q[F[:,2]])).sum()/6)
def boundary(E):
 f=np.sort(E[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1);u,c=np.unique(f,axis=0,return_counts=True);assert c.max()<=2;return u[c==1]
for k in names:
 q=np.load(A/k/'source-raw-and-lift.npz')
 if k=='v60PecAbd':t=np.load(A/k/'component0-exact-tets.npz');major=np.arange(len(q['positionsMm']))
 else:t=np.load(next(P('/tmp/'+('stern'if k=='v60PecStern'else'clav')+'-tets1130').rglob('quality-exact-tets.npz')));major=t['rawMajorIndices']
 W=t['nodesMm'];I=t['boundaryIndices'];E=t['elements'];V=W[I];mp=np.full(len(q['positionsMm']),-1,int);mp[major]=np.arange(len(major));F=mp[q['faces'][np.isin(q['faces'],major).all(1)]]
 assert (F>=0).all()
 pin=q['rawFixed0'][major]|q['rawFixed1'][major];assert np.array_equal(V[pin],q['positionsMm'][major][pin])
 sv=vol(V,F);assert abs(abs(sv)-t['restVolume'].sum())<1e-6
 if sv<0:F=F[:,[0,2,1]]
 assert hasattr(md,'Mesh64'),'double precision mesh unavailable'
 m=md.Mesh64(vert_properties=V.astype(np.float64),tri_verts=F.astype(np.uint64))
 x=md.Manifold(m);status=str(x.status());assert not x.is_empty(),(k,status)
 data.append({'id':k,'V':V,'F':F,'pins':pin,'minorPoints':int(len(q['positionsMm'])-len(V)),'minorFaces':int(len(q['faces'])-len(F)),'volume':float(abs(sv)),'manifoldVolume':float(x.volume()),'status':status})
 parts.append(x)
 print('UNION_PART',json.dumps({k:v for k,v in data[-1].items()if k not in ('V','F','pins')}),flush=True)
# A diagnostic union of closed principal material components. Source parts remain complete in original assets.
u=parts[0]+parts[1]+parts[2];assert not u.is_empty(),str(u.status())
m=u.to_mesh64();V=np.asarray(m.vert_properties)[:,:3];F=np.asarray(m.tri_verts).astype(int);E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,c=np.unique(E,axis=0,return_counts=True)
total=sum(x['volume']for x in data);prior=33.412773749415955+28.789444741902745
row={'vertices':len(V),'faces':len(F),'volume':float(u.volume()),'signedSurfaceVolume':vol(V,F),'expectedFromIndependentTetOverlap':total-prior,'volumeDifferenceMm3':float(u.volume()-(total-prior)),'boundaryEdges':int((c==1).sum()),'nonManifoldEdges':int((c>2).sum()),'status':str(u.status())}

# Independent winding test of all original non-boundary hard pins, plus
# outer surface equality to previously saved union and original face labels.
D=next(x.parent for x in P('/tmp/union1330').rglob('receipt.json'));saved=np.load(D/'union-principal-diagnostic.npz');assert np.array_equal(saved['positionsMm'],V)and np.array_equal(saved['faces'],F)
from scipy.spatial import cKDTree
points=vtk.vtkPoints();points.SetData(numpy_to_vtk(np.ascontiguousarray(V),deep=True));cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtkIdTypeArray(np.arange(len(F)+1,dtype=np.int64)*3,deep=True),numpy_to_vtkIdTypeArray(np.ascontiguousarray(F.ravel(),dtype=np.int64),deep=True));poly=vtk.vtkPolyData();poly.SetPoints(points);poly.SetPolys(cells);dist=vtk.vtkImplicitPolyDataDistance();dist.SetInput(poly)
tri=V[F];tree=cKDTree(V)
def winding(p):
 x=tri-p;a,b,c=x.transpose(1,0,2);na=np.linalg.norm(a,axis=1);nb=np.linalg.norm(b,axis=1);nc=np.linalg.norm(c,axis=1);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
 return float(np.arctan2(num,den).sum()/(2*np.pi))
pinRows=[]
for x in data:
 p=x['V'][x['pins']];v,ii=tree.query(p);records=[]
 for j in np.flatnonzero(v!=0):
  z=p[j];sd=float(dist.EvaluateFunction(z));w=winding(z)
  klass='boundary'if abs(sd)<1e-7 else 'inside'if abs(w-1)<1e-4 else 'outside'if abs(w)<1e-4 else 'ambiguous'
  records.append({'pinIndex':int(j),'coordinateMm':z.tolist(),'signedDistanceMm':sd,'winding':w,'class':klass})
 pinfo={'id':x['id'],'total':len(p),'boundaryExact':int((v==0).sum()),'windingInside':sum(r['class']=='inside'for r in records),'windingOutside':sum(r['class']=='outside'for r in records),'windingAmbiguous':sum(r['class']=='ambiguous'for r in records),'nonVertexBoundary':sum(r['class']=='boundary'for r in records),'signedPositiveButWindingInside':[r for r in records if r['signedDistanceMm']>1e-7 and r['class']=='inside'],'outsideOrAmbiguous':[r for r in records if r['class']in ('outside','ambiguous')]}
 pinRows.append({'summary':pinfo,'records':records});print('UNION_WINDING',json.dumps(pinfo),flush=True)
labels={}
for name in ['run_index','run_original_id','face_id','run_transform','merge_from_vert','merge_to_vert']:
 try:
  a=np.asarray(getattr(m,name));labels[name]={'shape':list(a.shape),'first':a.reshape(-1)[:20].tolist(),'uniqueCount':int(len(np.unique(a)))}
 except Exception as e:labels[name]={'unavailable':str(e)}
print('UNION_LABEL_METADATA',json.dumps(labels),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'unionVolume':row,'pinWinding':pinRows,'labels':labels,'releaseReady':False},indent=2))
