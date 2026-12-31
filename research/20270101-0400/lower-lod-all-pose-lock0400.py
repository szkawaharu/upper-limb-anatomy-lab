"""Union all finite analytic intermediate lower raw contact parent faces,
added/lost LOD parent pairs and complete reciprocal nearest witnesses.
Preserve every previous original owner/source lock; separate display
candidate, no source/fixed attachment change or clinical/release claim."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util
from scipy.spatial import cKDTree
G=Path('../grid0300');Q=Path('../grid0400');D=Path('../grid1400');P=Path('../grid0200/lower-raw');H=lambda b:hashlib.sha256(b).hexdigest();X=np.fromfile(P/'v59TrapLower-rawAtlas.bin','<f8').reshape(-1,3);F0=np.fromfile(P/'v59TrapLower-faces.bin','<u4').reshape(-1,3);z=np.load(G/'lower-lod-residual0330.npz');prior=set(json.load(open(G/'lower-lod-broad-residual-lock0300.json'))['sourceVertices']);tree=cKDTree(X);focus=set();guardParents=set();rows=[];pending=[]
cases=[(a,f'lower-lowwide-raw-a{a}-0400',f'lower-lowwide-lod-a{a}-0400')for a in [15,45,75]]+[(a,f'lower-seam-wide-interguard2-a{a:g}-0400',f'lower-lod-wide-interguard2-a{a:g}-0400')for a in [105,120,127.5,150,165]]
for a,raw,tag in cases:
 p=G/(tag+'-pairdiff0300.json');s=G/(tag+'-recip-muscles0300.json');b=G/(tag+'-bone-reciprocal0300.json')
 if not all(x.is_file()for x in [p,s,b]):pending.append(a);continue
 r=json.load(open(p));m=json.load(open(s));bo=json.load(open(b));assert r['unresolved']==0;assert len(bo['witnesses'])>=bo['totals']['worsened']+bo['totals']['uncertain'],('bone witness ledger incomplete',a)
 base=D/(raw+'-part');q=json.load(open(base/'receipt.json'));pa=np.fromfile(base/'lower-parents.bin','<u4');assert H(pa.tobytes())==q['parentSHA'];rawParent=set()
 for pp in (G/(raw+'-actual-audit')).glob('*-pairs.u32'):
  p0=np.fromfile(pp,'<u4').reshape(-1,2);rawParent.update(pa[p0[:,0]].tolist())
  if pp.name=='self-pairs.u32':rawParent.update(pa[p0[:,1]].tolist())
 changes={x[0]for v in r['rows']for x in v['addedPairs']+v['removedPairs']};rp=set(m['rawNearestParents']);lp=set(m['lodNearestParents']);bp=set()
 if bo['witnesses']:
  spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
  X0=np.fromfile(base/'lower-decoded.bin','<f8').reshape(-1,3)/.00555;F=np.fromfile(base/'lower-faces.bin','<u4').reshape(-1,3);lpa=np.fromfile(D/(tag+'-part')/'lower-parents.bin','<u4')
  Q0=np.array([x['posedBoneMm']for x in bo['witnesses']])
  with nd.Mesh(X0,F)as M:d,fi,_,fl,_=M.query(Q0,threads=4)
  bp.update(pa[fi].tolist());bp.update(lpa[[x['lodFace']for x in bo['witnesses']]].tolist())
 parents=rawParent|changes|rp|lp|bp;guardParents.update(parents);focus.update(F0[sorted(parents)].ravel().tolist())
 focus.update(z['sourceVertexIds'][z['faces'][np.isin(z['retainedFaceIds'],list(changes|rp|lp|bp))]].ravel().tolist())
 rows.append(dict(angle=a,rawContactParents=len(rawParent),changedParents=len(changes),rawReciprocalParents=len(rp),lodReciprocalParents=len(lp),newExternal=r['added'],lostExternal=r['removed'],muscleWorsened=m.get('totals',{}).get('worsened'),boneWitnessParents=len(bp),unionParents=len(parents)))
lock={i for ll in tree.query_ball_point(X[sorted(focus)],1.)for i in ll}|prior
out=dict(scope=__doc__,rows=rows,pendingAngles=pending,sourceVertices=sorted(lock),priorLocks=len(prior),additionalLocks=len(lock-prior),allParents=len(guardParents),sourcePadMm=1.,releaseReady=False)
(Q/'lower-lod-all-pose-lock0400.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='sourceVertices'})
