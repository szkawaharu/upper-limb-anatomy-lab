"""Materialize exact phase-selected grid inputs for source partition CI.
Do not rerun target fit or silently replace grid coefficients."""
from pathlib import Path
import numpy as np,json,hashlib,zipfile,io
R=Path('research/20261230-1200');P=Path('/tmp/native-lat-field0200');D=Path('../../work1200/results');D.mkdir(parents=True,exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(P/'manifest.json'));a=m['files']['sourceFloat32'];raw=(P/a['file']).read_bytes();assert H(raw)==a['sha256'];X=np.frombuffer(raw,a['dtype']).reshape(a['shape']);U=X.view('<u4')
r=json.load(open(R/'phase-map-recovery1200.json'));assert r['sourceSHA']==a['sha256'];parts=[]
for p in r['parts']:
 b=(R/p['file']).read_bytes();assert H(b)==p['sha256'];parts.append(b)
b=b''.join(parts);assert H(b)==r['archiveSHA'];z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip()is None
for p in r['rows']:
 b=z.read(p['file']);assert H(b)==p['sha256'];g=np.load(io.BytesIO(b));assert H(g['mapped'].tobytes())==p['mappedSHA'];V=U.copy();V[g['index']]^=g['xor'];v=V.view('<f4');assert H(v.tobytes())==p['positionSHA'];np.savez_compressed(D/(p['stem']+'.npz'),origin=g['origin'],step=g['step'],mapped=g['mapped'],sourceShape=g['sourceShape'],position=v,sourceSHA=g['sourceSHA']);c=R/(p['stem']+'-exactcertificate.json');q=json.load(open(c));assert q['gridSHA']==p['mappedSHA'] and q['allVolumeAndDirectionExact']and q['injectiveExactPL'];(D/c.name).write_bytes(c.read_bytes());print('restored',p['mode'],p['mappedSHA'])
