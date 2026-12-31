"""Exact centroid-fan compaction of high-angle upper H24/H6 and middle
H4 material charts. Each replacement lies in the same closed source
tetrahedron and original parent; retained GPU position bytes unchanged.
Independent rounded shape, mixed, shared, bone, actual and performance
checks are required. No visual or device release claim."""
from pathlib import Path
import sys
kind=sys.argv[1];seed=sys.argv[2];name=seed+'-compact1900';assert kind in ('middle','trap')
s=Path('research/20261231-1700/compact-fans1700.py').read_text();a=s.index("tag='middle-last-local");b=s.index("idx=np.argsort",a)
pre="""O=Path('../grid1900');O.mkdir(exist_ok=True);tag=seed;P=D/(tag+'-part');out=D/(name+'-part');out.mkdir(exist_ok=True);r=json.load(open(P/'receipt.json'))
"""
if kind=='middle':
 pre+="""
z0=np.load(D/(tag+'.npz'));h=int(z0['step']);assert h==4
src=D/'middle-canonical-partition-h4-p000';stem='middle-canonical-partition1430';z=np.load(src/(stem+'.npz'));sr=json.load(open(src/(stem+'.json')));assert sr['closedEdgeIncidence2']and sr['exactAreaConservedAllNondegenerateCutParents']
raw=np.fromfile(D/'middle-canonical1430/rawAtlas.f64','<f8').reshape(-1,3);F0=np.fromfile(D/'middle-canonical1430/faces.u32','<u4').reshape(-1,3);assert H(raw.tobytes())==r['sourceAtlasSHA']and H(F0.tobytes())==r['sourceFacesSHA']
def canon(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
bb=(src/(stem+'-exact.json.gz')).read_bytes();assert H(bb)==sr['exactCoordinatesGzipSHA'];C=[canon(v)for v in raw]+[tuple(Q(v)for v in p)for p in json.loads(gzip.decompress(bb))]
F=z['faces'];pa=z['parent'];levels=np.full(len(F),h,'u1');assert len(C)==len(z['source'])and H(F.tobytes())==r['facesSHA']and H(pa.tobytes())==r['parentSHA']
"""
else:
 pre+="""
G=Path('../grid1800');src=G/'upper132-local-h6-1800-source1800';z=np.load(src/'source.npz');sr=json.load(open(src/'receipt.json'));assert sr['allEdgeIncidence2']and sr['allAreaConservedExact']and sr['allFineChildrenNestedExact']
raw=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);F0=np.fromfile(D/'trap/trap-faces.u32','<u4').reshape(-1,3);assert H(raw.tobytes())==r['sourceSHA']and H(F0.tobytes())==r['sourceFacesSHA']
bb=(src/'new-exact.json.gz').read_bytes();assert H(bb)==sr['coordsGzipSHA'];C=[tuple(Q(float(x))for x in v)for v in raw]+[tuple(Q(v)for v in p)for p in json.loads(gzip.decompress(bb))]
F=z['faces'];pa=z['parents'];levels=z['levels'];assert len(C)==len(z['sourceMm'])and H(F.tobytes())==r['facesSHA']and H(pa.tobytes())==r['parentSHA']
# Grid metadata only. Exact source and unchanged pose fields already verified.
z0=np.load(D/'trap-ambient-h24-p001-w0-boneguard-neighbor.npz');z1=np.load(G/'upper135-local-h6-transfer1800.npz')
"""
s=s[:a]+pre+s[b:];a=s.index("H4=np.load");b=s.index('def sub',a)
charts="charts={int(a['step']):(tuple(Q(float(v))for v in a['lo']),tuple(map(int,a['n'])))for a in [z0"+(",z1"if kind=='trap'else"")+"]}\n"
s=s[:a]+charts+s[b:]
# Keep legacy source storage and exact parent map identifiers; tag-specific remap proof.
s=s.replace("O/'fan-remap1700.npz'","O/(name+'-remap1900.npz')").replace("O/'fancompact-receipt1700.json'","O/(name+'-receipt1900.json')")
if kind=='trap':
 s=s.replace("middle-","trap-").replace("'oldChildVertices':len(C)","'oldChildVertices':len(C),'vertices':len(used),'sourceClosedEdgeIncidence2':True").replace("'edgeRange':[float(er.min()),float(er.max())]","'minEdgeRatio':float(er.min()),'maxEdgeRatio':float(er.max()),'minAreaRatio':float(ar.min()),'maxAreaRatio':float(ar.max()),'edgeRange':[float(er.min()),float(er.max())]")
exec(compile(s,'compact-high','exec'))
