"""Deduplicate measured135 diagnostic shoulder gap witnesses by original bone
1mm source cell + nearest source muscle. Recover original nearest muscle
triangle and barycentric source point independently; only source-linked
soft guide candidates, not new owner assignments or medical boundaries.
Rib newly visible points remain separate visual-only witnesses."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,importlib.util
D=Path('research/20270101-0900');R=Path('/tmp/stock-broad0300');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
raw=(D/'visible-source-witness0900.json.gz').read_bytes();w=json.loads(gzip.decompress(raw));s=json.load(open(R/'receipt.json'));assert s['allPassed'];p=next(x for x in s['poses']if x['angle']==135)
bins={};rib={}
for x in sorted(w,key=lambda r:-(r['bothNearestMm']-r['sourceNearestMm'])):
 if x['uncertain']:continue
 pos=tuple(np.floor(x['boneSourceMm']).astype(int))
 if x['kind']=='persistentShoulder' and x['newSourceGapProxy']:
  key=(x['bone'],x['sourceNearestMuscle'],*pos);bins.setdefault(key,x)
 elif x['kind']=='newBoneFromLATorSerratus' and x['bothSameMm']-x['stockSameMm']>.5:
  key=(x['bone'],x['sameMuscle'],*pos);rib.setdefault(key,x)
nds=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(nds);nds.loader.exec_module(nd)
def rd(dir,r,dt):
 b=(dir/r['name']).read_bytes();assert H(b)==r['sha'];return np.frombuffer(b,dt).reshape(-1,3)
groups=[];witness=[]
for k in sorted({x['sourceNearestMuscle']for x in bins.values()}):
 rr=[x for x in bins.values()if x['sourceNearestMuscle']==k];a=next(x for x in s['source']if x['id']==k);V=rd(R/'reference',a['files']['rest'],'<f4').astype(float)/S;F=rd(R/'reference',a['files']['faces'],'<u4')
 if k=='v59Lat':
  m=json.load(open(P/'manifest.json'));r=m['files']['sourceFloat32'];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];V=np.frombuffer(b,r['dtype']).reshape(r['shape']).astype(float)/S;r=m['files']['faces'];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];F=np.frombuffer(b,r['dtype']).reshape(r['shape'])
 points=np.array([x['boneSourceMm']for x in rr]);withPose=np.array([x['bonePosedMm']for x in rr])
 with nd.Mesh(V,F)as M:d,fi,bc,fl,_=M.query(points,threads=2)
 assert np.max(np.abs(d-np.array([x['sourceSameMm']for x in rr])))<1e-8 and np.array_equal(fi,np.array([x['sourceFace']for x in rr]))
 near=np.einsum('ij,ijk->ik',bc,V[F[fi]])
 same=np.asarray([x['bothSameMm']for x in rr]);keep=(fl==0)|(np.abs(d)<=1e-6)
 for i,x in enumerate(rr):
  if not keep[i]:continue
  witness.append(dict(muscle=k,bone=x['bone'],view=x['view'],pixel=x['pixel'],originalBoneTriangle=x['boneRawTriangle'],originalBoneBary=x['boneBary'],boneSourceMm=x['boneSourceMm'],bonePosedMm=x['bonePosedMm'],originalMuscleFace=int(fi[i]),originalMuscleBary=bc[i].tolist(),muscleSourceMm=near[i].tolist(),originalSignedDistanceMm=float(d[i]),actualSameMuscleSignedMm=float(same[i]),originalNearestSourceEncodingSHA=H(V.tobytes()),sourceFacesSHA=H(F.tobytes()),softGapDiagnosticMm=float(max(d[i],0)+.5)))
 groups.append(dict(muscle=k,selected=len(rr),valid=int(keep.sum()),maxSourceToActualDistanceIncreaseMm=float((same-d).max()),sourceGeometryMmSHA=H(V.tobytes()),sourceFacesSHA=H(F.tobytes())))
rr=[dict(bone=x['bone'],stockOccluder=x['sameMuscle'],view=x['view'],pixel=x['pixel'],boneSourceMm=x['boneSourceMm'],bonePosedMm=x['bonePosedMm'],stockSameMm=x['stockSameMm'],bothSameMm=x['bothSameMm'],sourceSameMm=x['sourceSameMm'],sourceNearCoverageNotInferred=True)for x in rib.values()]
q={'scope':__doc__,'inputWitnessGzipSHA':H(raw),'uniquePersistentShoulder':len(bins),'validShoulderSourceWitnesses':len(witness),'uniqueNewBoneVisualOnly':len(rr),'groups':groups,'releaseReady':False}
(D/'compact-shoulder-gap-guide0900.json').write_text(json.dumps(q,indent=2));(D/'compact-shoulder-gap-guide0900.json.gz').write_bytes(gzip.compress(json.dumps({'scope':__doc__,'shoulder':witness,'visualOnlyNewBone':rr},separators=(',',':')).encode(),mtime=0));print(q)
