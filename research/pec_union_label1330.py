"""Diagnostic of one closed pectoralis-major principal volume from the three
original labelled subdivisions. Preserve all original materials/attachments
as inputs; never adopt a union unless exact pin embedding, labels and boundary
geometry are verified. Minor source components are explicitly not discarded.
"""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
import manifold3d as md
O=P('test-results/v077-pec-union-label1330');O.mkdir(parents=True,exist_ok=True)
A=next(x.parent for x in P('/tmp/pecraw1130').rglob('receipt.json'))
startID=md.Manifold.reserve_ids(3)
names=['v60PecStern','v60PecAbd','v60PecClav'];parts=[];data=[]
def vol(P,F):
 q=P-P.mean(0);return float(np.einsum('ij,ij->i',q[F[:,0]],np.cross(q[F[:,1]],q[F[:,2]])).sum()/6)
def boundary(E):
 f=np.sort(E[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1);u,c=np.unique(f,axis=0,return_counts=True);assert c.max()<=2;return u[c==1]
for partIndex,k in enumerate(names):
 q=np.load(A/k/'source-raw-and-lift.npz')
 if k=='v60PecAbd':t=np.load(A/k/'component0-exact-tets.npz');major=np.arange(len(q['positionsMm']))
 else:t=np.load(next(P('/tmp/'+('stern'if k=='v60PecStern'else'clav')+'-tets1130').rglob('quality-exact-tets.npz')));major=t['rawMajorIndices']
 W=t['nodesMm'];I=t['boundaryIndices'];E=t['elements'];V=W[I];mp=np.full(len(q['positionsMm']),-1,int);mp[major]=np.arange(len(major));F=mp[q['faces'][np.isin(q['faces'],major).all(1)]]
 assert (F>=0).all()
 pin=q['rawFixed0'][major]|q['rawFixed1'][major];assert np.array_equal(V[pin],q['positionsMm'][major][pin])
 sv=vol(V,F);assert abs(abs(sv)-t['restVolume'].sum())<1e-6
 if sv<0:F=F[:,[0,2,1]]
 assert hasattr(md,'Mesh64'),'double precision mesh unavailable'
 m=md.Mesh64(vert_properties=V.astype(np.float64),tri_verts=F.astype(np.uint64),run_index=np.array([0,len(F)*3],np.uint64),run_original_id=np.array([startID+partIndex],np.uint32),face_id=np.arange(len(F),dtype=np.uint64))
 x=md.Manifold(m);status=str(x.status());assert not x.is_empty(),(k,status)
 data.append({'id':k,'V':V,'F':F,'pins':pin,'minorPoints':int(len(q['positionsMm'])-len(V)),'minorFaces':int(len(q['faces'])-len(F)),'volume':float(abs(sv)),'manifoldVolume':float(x.volume()),'status':status})
 parts.append(x)
 print('UNION_PART',json.dumps({k:v for k,v in data[-1].items()if k not in ('V','F','pins')}),flush=True)
# A diagnostic union of closed principal material components. Source parts remain complete in original assets.
u=parts[0]+parts[1]+parts[2];assert not u.is_empty(),str(u.status())
m=u.to_mesh64();V=np.asarray(m.vert_properties)[:,:3];F=np.asarray(m.tri_verts).astype(int);E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,c=np.unique(E,axis=0,return_counts=True)
total=sum(x['volume']for x in data);prior=33.412773749415955+28.789444741902745
row={'vertices':len(V),'faces':len(F),'volume':float(u.volume()),'signedSurfaceVolume':vol(V,F),'expectedFromIndependentTetOverlap':total-prior,'volumeDifferenceMm3':float(u.volume()-(total-prior)),'boundaryEdges':int((c==1).sum()),'nonManifoldEdges':int((c>2).sum()),'status':str(u.status())}

# Verify each union triangle retains the identity of its source and parent face.
start=np.asarray(m.run_index,dtype=int);ids=np.asarray(m.run_original_id,dtype=int);face=np.asarray(m.face_id,dtype=int)
print('UNION_LABEL_RAW',json.dumps({'startID':int(startID),'runIndex':start.tolist(),'originalIds':ids.tolist(),'faceIdCount':len(face),'outputFaces':len(F)}),flush=True)
assert len(start)==len(ids)+1 and start[0]==0 and start[-1]==3*len(F) and (start%3==0).all()
region=np.full(len(F),-1,int)
for a,b,id in zip(start[:-1],start[1:],ids):region[a//3:b//3]=int(id)-int(startID)
assert (region>=0).all()and (region<3).all()and len(face)==len(F)
out=[]
for i,x in enumerate(data):
 ix=np.flatnonzero(region==i);src=x['V'][x['F'][face[ix]]];dst=V[F[ix]];assert face[ix].min()>=0 and face[ix].max()<len(x['F'])
 u=src[:,1]-src[:,0];v=src[:,2]-src[:,0];n=np.cross(u,v);nl=np.linalg.norm(n,axis=1);assert (nl>0).all()
 diff=dst-src[:,0,None];plane=np.abs(np.einsum('nij,nj->ni',diff,n))/nl[:,None]
 den=nl**2;b1=np.einsum('nij,nj->ni',np.cross(diff,v[:,None]),n)/den[:,None];b2=np.einsum('nij,nj->ni',np.cross(u[:,None],diff),n)/den[:,None];b0=1-b1-b2
 res={'id':x['id'],'outputFaces':len(ix),'sourceFaceCount':len(np.unique(face[ix])),'maxPlaneErrorMm':float(plane.max()),'minBarycentric':float(np.minimum.reduce([b0,b1,b2]).min()),'outsideParentBeyond1e-8':int((np.minimum.reduce([b0,b1,b2])<-1e-8).any(1).sum()),'maxParentPlaneBeyond1e-8':int((plane>1e-8).any(1).sum())}
 out.append(res);print('UNION_LABEL_CHECK',json.dumps(res),flush=True)
f=O/'union-labelled-principal-diagnostic.npz';np.savez_compressed(f,positionsMm=V,faces=F,region=region,originalFace=face);row['labelledSHA']=hashlib.sha256(f.read_bytes()).hexdigest()
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'union':row,'labels':out,'releaseReady':False},indent=2))
