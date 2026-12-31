"""Source lock footprint from actual raw ambient chart at 135 degrees.
Preserve existing raw contact parents and conservatively near-bone
parents; lock failed dynamic LOD witness neighborhoods as separate
display geometry. Does NOT infer anatomical attachment ownership."""
from pathlib import Path
import json,numpy as np,hashlib,sys,importlib.util,vtk
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
from vtk.util.numpy_support import vtk_to_numpy
G=Path('../grid0230');G0=Path('../grid0200');D=Path('../grid1400');P=G0/'lower-raw';k='v59TrapLower';S=.00555;tag=sys.argv[1];prev=sys.argv[2];out=sys.argv[3];pad=float(sys.argv[4]);bonePad=float(sys.argv[5]);seed='lower-scapula-gap-a0200';H=lambda b:hashlib.sha256(b).hexdigest()
X=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F0=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3)
A=D/(seed+'-part');r=json.load(open(A/'receipt.json'));Y=np.fromfile(A/'lower-decoded.bin','<f8').reshape(-1,3)/S;F=np.fromfile(A/'lower-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(A/'lower-parents.bin','<u4');assert H(F.tobytes())==r['facesSHA']and H(pa.tobytes())==r['parentSHA']
# Exact broad's candidate parent subset is conservative: includes
# separated triangle rows, not just those classified as contact.
rawContact=set()
for p in (G0/(seed+'-actual-audit')).glob('*-pairs.u32'):
 i=np.fromfile(p,'<u4').reshape(-1,2);rawContact.update(pa[i[:,0]].tolist())
 if p.name=='self-pairs.u32':rawContact.update(pa[i[:,1]].tolist())
q=json.load(open(G0/(tag+'-pairdiff0100.json')));newParents={p[0]for a in q['rows']for p in a['addedPairs']};removedParents={p[0]for a in q['rows']for p in a['removedPairs']}
# Bone pose is the same exact measured rig, source bvh is closed.
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));a=next(x for x in atlas['verified']if x['id']=='FMA13395');fn=Path('/tmp/atlas0530/FMA13395.stl');assert H(fn.read_bytes())==a['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(fn));reader.Update();o=reader.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];Fb=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
rig=json.load(open('/tmp/stock-midpoint0030/receipt.json'));rb=next(x['meta']['bones']['scapula']for x in rig['poses']if x['angle']==135);Yb=Rotation.from_quat(rb['q']).inv().apply(Y-np.array(rb['p'])/S)+np.array(rb['rest'])/S
# Conservative per-triangle distance bound: if one vertex distance is
# greater than max edge-radius+pad, entire triangle is clear. Otherwise
# retain raw parent. Signed distance uses inside as zero.
T=Yb[F];lo=V.min(0)-bonePad;hi=V.max(0)+bonePad;ids=np.flatnonzero(((T.min(1)<=hi)&(T.max(1)>=lo)).all(1));vi=np.unique(F[ids]);spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(V,Fb)as mesh:d,_,_,flag,_=mesh.query(Yb[vi],threads=4)
dd=np.maximum(d,0)[np.searchsorted(vi,F[ids])];radius=np.linalg.norm(T[ids]-T[ids][:,[1,2,0]],axis=2).max(1);# max vertex distance offers valid lower bound for every point via diameter
near=ids[dd.max(1)<=radius+bonePad];boneParents=set(pa[near].tolist())
prevLocks=set(json.load(open(prev))['sourceVertices']);lockedParents=rawContact|newParents|removedParents|boneParents;focus=set(F0[sorted(lockedParents)].ravel().tolist())
# Include original LOD source triangles where new parent witnesses were
# generated (the retained parent geometry may differ from raw).
lod=np.load(G/'lower-lod-contact-a0230.npz');pa0=lod['retainedFaceIds'];focus.update(lod['sourceVertexIds'][lod['faces'][np.isin(pa0,list(newParents))]].ravel().tolist())
tree=cKDTree(X);extra={i for j in tree.query_ball_point(X[sorted(focus)],pad)for i in j};extra.update(prevLocks)
r=dict(scope=__doc__,seed=seed,lodCandidate=tag,rawBroadContactParents=len(rawContact),newLodParents=len(newParents),lostLodParents=len(removedParents),scapulaNearParents=len(boneParents),protectedRawParents=len(lockedParents),bonePadMm=bonePad,sourcePadMm=pad,previousLocks=len(prevLocks),sourceVertices=sorted(extra),lockedVertices=len(extra),sourceContactWitnessOnly=True,releaseReady=False)
(G/(out+'.json')).write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items()if k!='sourceVertices'})
