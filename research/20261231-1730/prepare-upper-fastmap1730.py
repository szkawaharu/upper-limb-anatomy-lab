"""Map data for independent local typed-array performance diagnostic.
No change of actual renderer, source owner rows, or vetted geometry.
The floating arithmetic variant must be compared to the exact rational
decoded reference before any use."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
D=Path('../grid1400');G=Path('../grid1730');P=G/'upper-fastmap1730';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
C=D/'trap-partition-h24-p001/trap-bary1400.json.gz';assert C.exists();r=json.load(gzip.open(C));w=r['weights'];N=len(w);j=np.array([x[:4]for x in w],'<u4');a=np.array([[float(t/x[-1])for t in x[4:8]]for x in w],'<f8')
assert np.max(np.abs(a.sum(1)-1))<1e-15
keep=np.load(G/'upper-fan-remap1730.npz')['keptOriginalVertexIds'];U=D/'trap-intermediate-105-1500-rayfit1530-part';F=D/'trap-intermediate-105-fancompact1730-part'
for name,v in [('full-j.u32',j),('full-w.f64',a),('fan-j.u32',j[keep]),('fan-w.f64',a[keep]),('keep.u32',keep),('owner.u8',np.fromfile(D/'trap/trap-owner.u8','u1'))]:v.tofile(P/name)
meta=[]
for angle in [45,75,105,130,132]:
 tag=f'trap-intermediate-{angle}-1500'+('-rayfit1530'if angle==105 else'');z=np.load(D/(tag+'.npz'));assert np.array_equal(z['lo'],r['lo'])and list(z['n'])==r['n'];z['field'].astype('<f8').tofile(P/f'{angle}-field.f64')
 for mode,part in [('full',D/(tag+'-part')),('fan',D/(f'trap-intermediate-{angle}-fancompact1730-part'))]:
  q=json.load(open(part/'receipt.json'));b={}
  for k in ['hi','lo','faces','decoded']:
   bb=(part/f'trap-{k}.bin').read_bytes();assert H(bb)==q[{'hi':'highSHA','lo':'lowSHA','faces':'facesSHA','decoded':'decodedSHA'}[k]];b[k]=H(bb)
   # snapshot references remain exact; locally copy only compact benchmark arrays
   (P/f'{angle}-{mode}-{k}.bin').write_bytes(bb)
  meta.append(dict(angle=angle,mode=mode,vertices=q['vertices'],faces=q['childFaces'],sha=b))
(P/'manifest.json').write_text(json.dumps(dict(scope=__doc__,rows=meta,releaseReady=False),indent=2))
print('vertices',N,len(keep))
