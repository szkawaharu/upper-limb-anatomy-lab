"""Exact convex interior centroid fan compaction of checked upper
trapezius at 105, same material H24 chart and original parents.
No source positions, inherited pin bytes, exact geometry or source face
reassignment. Decoded contact, bone and WebKit normal tests separate."""
from pathlib import Path
s=Path('research/20261231-1700/compact-fans1700.py').read_text()
a=s.index("tag='middle-last-local");b=s.index("idx=np.argsort",a)
s=s[:a]+"""
tag='trap-intermediate-105-1500-rayfit1530';name='trap-intermediate-105-fancompact1730';P=D/(tag+'-part');out=D/(name+'-part');out.mkdir(exist_ok=True);r=json.load(open(P/'receipt.json'))
z0=np.load(D/(tag+'.npz'));h=int(z0['step']);src=D/f'trap-partition-h{h:g}-p001';stem='trap-source-partition1400';z=np.load(src/(stem+'.npz'));sr=json.load(open(src/(stem+'.json')));assert sr['closedEdgeIncidence2']and sr['exactAreaConservedAllNondegenerateCutParents']
raw=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);F0=np.fromfile(D/'trap/trap-faces.u32','<u4').reshape(-1,3);assert H(raw.tobytes())==r['sourceSHA']and H(F0.tobytes())==json.load(open(D/'trap/trap-compare-manifest.json'))['facesSHA']
b=(src/(stem+'-exact.json.gz')).read_bytes();assert H(b)==sr['exactCoordinatesGzipSHA'];C=[tuple(Q(float(q))for q in v)for v in raw]+[tuple(Q(v)for v in p)for p in json.loads(gzip.decompress(b))]
F=z['faces'];pa=z['parent'];levels=np.full(len(F),h,'u1');assert len(C)==len(z['source']) and H(F.tobytes())==r['facesSHA']and H(pa.tobytes())==r['parentSHA']
"""+s[b:]
a=s.index("H4=np.load");b=s.index('def sub',a);s=s[:a]+"""charts={h:(tuple(Q(float(v))for v in z0['lo']),tuple(map(int,z0['n'])))}
"""+s[b:]
s=s.replace("middle-","trap-").replace("O=Path('../grid1700')","O=Path('../grid1730')").replace("fan-remap1700.npz","upper-fan-remap1730.npz").replace("fancompact-receipt1700.json","upper-fancompact-receipt1730.json")
# Upper receiver uses original source in mm and different legacy key names.
s=s.replace("'oldChildVertices':len(C)","'oldChildVertices':len(C),'vertices':len(used),'sourceClosedEdgeIncidence2':True")
s=s.replace('one closed H4/H2 material','one closed source H24 material').replace("'edgeRange':[float(er.min()),float(er.max())]","'minEdgeRatio':float(er.min()),'maxEdgeRatio':float(er.max()),'minAreaRatio':float(ar.min()),'maxAreaRatio':float(ar.max()),'edgeRange':[float(er.min()),float(er.max())]")
exec(compile(s,'compact-upper-fans','exec'))
