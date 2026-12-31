"""Union of current exact measured broad-pose raw contact parents,
new/lost LOD parent pairs and complete reciprocal nearest witnesses.
Retain prior neutral/135 source and true owner locks. Stock query
surfaces are observed, not asserted anatomical truth."""
from pathlib import Path
import json,numpy as np,hashlib,sys,importlib.util,vtk
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
from vtk.util.numpy_support import vtk_to_numpy
G=Path('../grid0300');D=Path('../grid1400');P=Path('../grid0200/lower-raw');k='v59TrapLower';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
X=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F0=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);z=np.load(G/'lower-lod-depth2-0300.npz');prior=set(json.load(open(G/'lower-lod-depth-lock2-0300.json'))['sourceVertices'])
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={x['id']:x for x in atlas['verified']};rig=json.load(open('/tmp/stock-broad0300/receipt.json'));spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
fp=Path('/tmp/atlas0530/FMA13395.stl');assert H(fp.read_bytes())==ix['FMA13395']['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(fp));rd.Update();o=rd.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];Fb=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
focus=set();rows=[];allParents=set()
with nd.Mesh(V,Fb)as mesh:
 for a in [30,60,90,171]:
  seed=f'lower-scapula-gap-a{a}-0300' if a in [30,60]else 'lower-smooth-ambient-a90-h16-rank00200'if a==90 else 'lower-raw-held135-a171-0300';L=D/(seed+'-part');q=json.load(open(L/'receipt.json'));pa=np.fromfile(L/'lower-parents.bin','<u4');assert H(pa.tobytes())==q['parentSHA']
  raw=set()
  for pp in (G/(seed+'-actual-audit')).glob('*-pairs.u32'):
   p=np.fromfile(pp,'<u4').reshape(-1,2);raw.update(pa[p[:,0]].tolist())
   if pp.name=='self-pairs.u32':raw.update(pa[p[:,1]].tolist())
  t=f'lower-lod-depth2-broad-a{a}-0300';r=json.load(open(G/(t+'-pairdiff0300.json')));added={x[0]for p in r['rows']for x in p['addedPairs']};removed={x[0]for p in r['rows']for x in p['removedPairs']}
  s=json.load(open(G/(t+'-recip-muscles0300.json')));rp=set(s['rawNearestParents']);lp=set(s['lodNearestParents'])
  Y=np.fromfile(L/'lower-decoded.bin','<f8').reshape(-1,3)/S;F=np.fromfile(L/'lower-faces.bin','<u4').reshape(-1,3);rb=next(x['meta']['bones']['scapula']for x in rig['poses']if x['angle']==a);Yb=Rotation.from_quat(rb['q']).inv().apply(Y-np.array(rb['p'])/S)+np.array(rb['rest'])/S
  T=Yb[F];pad=1.25;lo=V.min(0)-pad;hi=V.max(0)+pad;ids=np.flatnonzero(((T.min(1)<=hi)&(T.max(1)>=lo)).all(1));vi=np.unique(F[ids]);d,_,_,_,_=mesh.query(Yb[vi],threads=4);dd=np.maximum(d,0)[np.searchsorted(vi,F[ids])];radius=np.linalg.norm(T[ids]-T[ids][:,[1,2,0]],axis=2).max(1);bp=set(pa[ids[dd.max(1)<=radius+pad]].tolist())
  parents=raw|added|removed|rp|lp|bp;allParents.update(parents);focus.update(F0[sorted(parents)].ravel().tolist());focus.update(z['sourceVertexIds'][z['faces'][np.isin(z['retainedFaceIds'],list(added|removed|lp))]].ravel().tolist())
  rows.append(dict(angle=a,rawBroadContactParents=len(raw),newLodParents=len(added),lostLodParents=len(removed),rawReciprocalParents=len(rp),lodReciprocalParents=len(lp),scapulaNearParents=len(bp),unionParents=len(parents)))
tree=cKDTree(X);locked={i for ll in tree.query_ball_point(X[sorted(focus)],1.0)for i in ll}|prior;q=dict(scope=__doc__,sourceVertices=sorted(locked),rows=rows,allProtectedParents=len(allParents),priorLocks=len(prior),additionalLocks=len(locked-prior),lockedVertices=len(locked),sourcePadMm=1.,bonePadMm=1.25,releaseReady=False);(G/'lower-lod-broad-lock0300.json').write_text(json.dumps(q,indent=2));print({k:v for k,v in q.items()if k!='sourceVertices'})
