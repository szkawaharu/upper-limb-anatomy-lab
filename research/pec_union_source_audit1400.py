"""Separate unmodified raw principal source from the derived conforming rest
material used by the previous label union. No changes to source geometry, no
acceptance of self-intersections or release; matches original parent labels."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
import manifold3d as md
O=P('test-results/v077-pec-union-source-audit1400');O.mkdir(parents=True,exist_ok=True)
A=next(x.parent for x in P('/tmp/pecraw1130').rglob('receipt.json'))
startID=md.Manifold.reserve_ids(3);derivedID=md.Manifold.reserve_ids(3)
names=['v60PecStern','v60PecAbd','v60PecClav'];parts=[];data=[];derivParts=[]
def vol(P,F):
 q=P-P.mean(0);return float(np.einsum('ij,ij->i',q[F[:,0]],np.cross(q[F[:,1]],q[F[:,2]])).sum()/6)
def boundary(E):
 f=np.sort(E[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1);u,c=np.unique(f,axis=0,return_counts=True);assert c.max()<=2;return u[c==1]
for partIndex,k in enumerate(names):
 q=np.load(A/k/'source-raw-and-lift.npz')
 if k=='v60PecAbd':t=np.load(A/k/'component0-exact-tets.npz');major=np.arange(len(q['positionsMm']))
 else:t=np.load(next(P('/tmp/'+('stern'if k=='v60PecStern'else'clav')+'-tets1130').rglob('quality-exact-tets.npz')));major=t['rawMajorIndices']
 W=t['nodesMm'];I=t['boundaryIndices'];E=t['elements'];derivedV=W[I];V=q['positionsMm'][major];mp=np.full(len(q['positionsMm']),-1,int);mp[major]=np.arange(len(major));F=mp[q['faces'][np.isin(q['faces'],major).all(1)]]
 assert (F>=0).all()
 pin=q['rawFixed0'][major]|q['rawFixed1'][major];assert np.array_equal(derivedV[pin],q['positionsMm'][major][pin])
 sv=vol(V,F);assert abs(abs(vol(derivedV,F))-t['restVolume'].sum())<1e-6
 if sv<0:F=F[:,[0,2,1]]
 assert hasattr(md,'Mesh64'),'double precision mesh unavailable'
 m=md.Mesh64(vert_properties=V.astype(np.float64),tri_verts=F.astype(np.uint64),run_index=np.array([0,len(F)*3],np.uint64),run_original_id=np.array([startID+partIndex],np.uint32),face_id=np.arange(len(F),dtype=np.uint64))
 x=md.Manifold(m);status=str(x.status());
 dm=md.Mesh64(vert_properties=derivedV.astype(np.float64),tri_verts=F.astype(np.uint64),run_index=np.array([0,len(F)*3],np.uint64),run_original_id=np.array([derivedID+partIndex],np.uint32),face_id=np.arange(len(F),dtype=np.uint64))
 dx=md.Manifold(dm);assert not dx.is_empty()
 derivParts.append(dx);delta=np.linalg.norm(V-derivedV,axis=1)
 data.append({'id':k,'V':V,'derivedV':derivedV,'F':F,'pins':pin,'originalVsDerivedChangedVertices':int(np.sum(delta>0)),'originalVsDerivedMaxMm':float(delta.max()),'originalVsDerivedChangedFaces':int(np.any(delta[F]>0,axis=1).sum()),'originalVsDerivedFixedExact':bool(np.array_equal(V[pin],derivedV[pin])),'rawClosedVolume':float(abs(sv)),'derivedClosedVolume':float(abs(vol(derivedV,F))),'minorPoints':int(len(q['positionsMm'])-len(V)),'minorFaces':int(len(q['faces'])-len(F)),'volume':float(abs(sv)),'manifoldVolume':float(x.volume()),'status':status})
 parts.append(x)
 print('UNION_PART',json.dumps({k:v for k,v in data[-1].items()if k not in ('V','derivedV','F','pins')}),flush=True)

# Previous derived union and raw counterpart, both with explicit parent labels.
def analyse(label,parts,baseID,derived):
 if any(x.is_empty()for x in parts):return {'label':label,'success':False,'reason':'input rejected by Manifold','statuses':[str(x.status())for x in parts]}
 u=parts[0]+parts[1]+parts[2]
 if u.is_empty():return {'label':label,'success':False,'reason':'empty union','status':str(u.status())}
 m=u.to_mesh64();V=np.asarray(m.vert_properties)[:,:3];F=np.asarray(m.tri_verts).astype(int)
 start=np.asarray(m.run_index,dtype=int);ids=np.asarray(m.run_original_id,dtype=int);face=np.asarray(m.face_id,dtype=int)
 assert len(start)==len(ids)+1 and start[0]==0 and start[-1]==3*len(F) and (start%3==0).all()
 region=np.full(len(F),-1,int)
 for a,b,id in zip(start[:-1],start[1:],ids):region[a//3:b//3]=int(id)-int(baseID)
 assert (region>=0).all()and (region<3).all()and len(face)==len(F)
 E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,edgeCount=np.unique(E,axis=0,return_counts=True)
 tri=V[F];area=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)/2
 rows=[]
 for i,x in enumerate(data):
  ix=np.flatnonzero(region==i);dst=V[F[ix]]
  assert face[ix].min()>=0 and face[ix].max()<len(x['F'])
  rr={'region':x['id'],'faces':len(ix),'zeroAreaFaces':int((area[ix]==0).sum())}
  for k in ['V','derivedV']:
   src=x[k][x['F'][face[ix]]];a=src[:,1]-src[:,0];b=src[:,2]-src[:,0];n=np.cross(a,b);nl=np.linalg.norm(n,axis=1)
   if not (nl>0).all():
    rr[k]={'degenerateParentFaces':int((nl==0).sum())};continue
   diff=dst-src[:,0,None];plane=np.abs(np.einsum('nij,nj->ni',diff,n))/nl[:,None]
   den=nl**2;b1=np.einsum('nij,nj->ni',np.cross(diff,b[:,None]),n)/den[:,None];b2=np.einsum('nij,nj->ni',np.cross(a[:,None],diff),n)/den[:,None];b0=1-b1-b2
   rr[k]={'maxPlaneErrorMm':float(plane.max()),'outsideParentBeyond1e-8':int((np.minimum.reduce([b0,b1,b2])<-1e-8).any(1).sum()),'parentPlaneBeyond1e-8':int((plane>1e-8).any(1).sum()),'maxOriginalParentNodeDeltaMm':float(np.linalg.norm(x['V'][x['F'][face[ix]]]-x['derivedV'][x['F'][face[ix]]],axis=2).max())}
  rows.append(rr)
 from scipy.spatial import cKDTree
 pins=np.concatenate([x['V'][x['pins']]for x in data]);pins=np.unique(pins,axis=0);d,_=cKDTree(V).query(pins)
 X=pins[d!=0];wi=[]
 for p in X:
  a,b,c=(tri-p).transpose(1,0,2);na=np.linalg.norm(a,axis=1);nb=np.linalg.norm(b,axis=1);nc=np.linalg.norm(c,axis=1);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
  wi.append(float(np.arctan2(num,den).sum()/(2*np.pi)))
 wi=np.array(wi);good=np.abs(wi-1)<1e-4
 res={'label':label,'success':True,'vertices':len(V),'exactUniqueVertices':len(np.unique(V,axis=0)),'faces':len(F),'zeroAreaFaces':int((area==0).sum()),'minAreaMm2':float(area.min()),'volumeMm3':float(u.volume()),'boundaryEdges':int((edgeCount==1).sum()),'nonmanifoldEdges':int((edgeCount>2).sum()),'parentAudit':rows,'fixedPointCopiesUnique':len(pins),'fixedBoundaryExact':int((d==0).sum()),'fixedInteriorWinding':int(good.sum()),'fixedOther':int((~good).sum())}
 f=O/(label+'-principal-union.npz');np.savez_compressed(f,positionsMm=V,faces=F,region=region,originalFace=face);res['artifactSha']=hashlib.sha256(f.read_bytes()).hexdigest()
 return res
a=analyse('raw',parts,startID,False);b=analyse('derived',derivParts,derivedID,True)
for r in [a,b]:print('UNION_SOURCE_AUDIT',json.dumps(r),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'parts':[{k:v for k,v in x.items()if k not in ('V','derivedV','F','pins')}for x in data],'raw':a,'derived':b,'releaseReady':False},indent=2))
