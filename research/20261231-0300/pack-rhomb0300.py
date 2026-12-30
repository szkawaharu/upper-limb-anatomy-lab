from pathlib import Path
import numpy as np,json,hashlib,zipfile
D=Path('work0300');R=Path('/tmp/stock-trap0300');K='v58RhomboidMinor';O=D/'stage/research/20261231-0300';P=D/'rhomb-payload';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
F=(R/'reference'/f'{K}-faces.bin').read_bytes();(P/'rhomb-faces.u32').write_bytes(F);G=np.frombuffer(F,'<u4').reshape(-1,3);C=np.fromfile(D/'results/rhomboid-protected.u8','u1').astype(bool)
rows=[]
for a in (30,60):
 q=json.load(open(D/'results'/f'coupled-v4-rest-8-{a}-bone-shape.json'));s=q['shape'];raw=(D/'results'/f'coupled-v4-rest-8-{a}.f32').read_bytes();assert H(raw)==s['sha'];V=np.frombuffer(raw,'<f4').reshape(-1,3);B=np.fromfile(R/f'{K}-{a}.f32','<f4').reshape(-1,3);assert np.array_equal(V[C],B[C]);r=json.load(open(D/f'rhomb-audit-coupled-v4-rest-8-{a}/receipt.json'));assert r['geometrySHA']==H(raw)
 assert all(not(s[z]['newLow']or s[z]['newHigh']or s[z]['worseLow']or s[z]['worseHigh'])for z in ('edge','area'))
 assert not(s['orientationStockBelowHalf']or s['orientationSourceNewBelowHalf']or s['orientationSourceWorseAlreadyBelowHalf']or q['summary']['violations']or q['summary']['unresolved'])
 cr=json.load(open(D/'results'/f'coupled-v4-rest-8-{a}-comparison.json'));assert all(not(x['added']or x['higherDimension']or x.get('sharedAdded',[]))for x in cr['rows'])
 (P/f'rhomb-{a}.f32').write_bytes(raw);rows.append({'angle':a,'positionSHA':H(raw),'stockSHA':H(B.tobytes()),'changedVertices':int(np.any(V!=B,axis=1).sum()),'protectedVertices':int(C.sum())})
m={'scope':'Historical trap with exact constrained rhomboid minor relative static partial improvement; both samples only, remaining mutual violations, not release.','vertices':len(C),'faces':len(G),'facesSHA':H(F),'protectedSHA':H(C.astype('u1').tobytes()),'rows':rows,'releaseReady':False};(P/'rhomb-compare-manifest.json').write_text(json.dumps(m,indent=2))
with zipfile.ZipFile(O/'rhomb-payload0300.zip','w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for x in sorted(P.iterdir()):z.write(x,x.name)
b=(O/'rhomb-payload0300.zip').read_bytes();(O/'rhomb-payload0300.json').write_text(json.dumps({'zipSHA':H(b),'bytes':len(b),'files':[{'file':x.name,'sha256':H(x.read_bytes()),'bytes':x.stat().st_size}for x in sorted(P.iterdir())]},indent=2));print(m,len(b),H(b))
