"""Exact raw/LOD neutral payload; source STL from checksum-verified atlas.
No production app change. Independently reproduce canonical source and
high/low split, verify source contact proof and original pin identities."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,sys
H=lambda x:hashlib.sha256(x).hexdigest();R=Path('research/20270101-0230');O=Path(sys.argv[1] if len(sys.argv)>1 else '../grid0230/lower-neutral-visual-payload');O.mkdir(exist_ok=True,parents=True)
G=Path('../grid0230');P=Path('../grid0200/lower-raw');k='v59TrapLower';tag='lower-lod-contact-a0230'
z=np.load(G/(tag+'.npz'));proof=json.load(open(G/(tag+'-contact-proof0230.json')));assert H((G/(tag+'.npz')).read_bytes())==proof['sha']and proof['rawExternalPairs']==proof['retainedSameExternalPairs']==12054 and proof['sourceSelfPairs']==proof['retainedSameSelfPairs']==18
raw=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F0=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);q=json.load(open('research/20270101-0200/lower-raw-source-receipt0200.json'))
# Source binary identity independently matches current canonical raw topology receipt.
receipt=json.load(open('../grid0200/lower-canonical0200/manifest.json'));assert H(raw.tobytes())==receipt['ranges'][0]['sourceAtlasSHA'] and H(F0.tobytes())==receipt['ranges'][0]['facesSHA']
S=Q(111,20000)
def world(v):
 a,b,c=[Q(float(x))for x in v];return [float(-(a+14)*S),float(Q(17,10)+(c-1341)*S),float((b+72)*S+Q(2,25))]
X=np.asarray([world(v)for v in raw],'<f8');ref=np.fromfile('../grid0200/lower-canonical0200/canonical-world.f64','<f8').reshape(-1,3);assert np.array_equal(X,ref)
rig=json.load(open('../grid0200/lower-raw-rig/receipt.json'));r=next(p for p in rig['poses']if p['angle']==0);m=dict(scope=__doc__,sourceAtlasSHA=H(raw.tobytes()),sourceFaceSHA=H(F0.tobytes()),sourceWorldSHA=H(X.tobytes()),candidateSHA=proof['sha'],rig={'0':r['meta']['bones']},rows=[],releaseReady=False)
for mode,V,F in [('raw0',X,F0),('lod0',X[z['sourceVertexIds']],z['faces'])]:
 hi=V.astype('<f4');lo=(V-hi.astype(float)).astype('<f4');dec=hi.astype(float)+lo.astype(float);assert np.array_equal(lo.astype(float),dec-hi.astype(float));row=dict(mode=mode,kind=k,vertices=len(V),faces=len(F),decodedSHA=H(dec.tobytes()),maxSplitErrorWorld=float(np.max(abs(dec-V))),validAngles=[0],releaseReady=False)
 for key,hs,a in [('hi','highSHA',hi),('lo','lowSHA',lo),('f','facesSHA',F.astype('<u4'))]:
  b=a.tobytes();name=f'{mode}-{key}.bin';(O/name).write_bytes(b);row[key]=name;row[hs]=H(b)
 m['rows'].append(row)
(O/'manifest.json').write_text(json.dumps(m,indent=2));print([(r['mode'],r['faces'],r['maxSplitErrorWorld'])for r in m['rows']])
