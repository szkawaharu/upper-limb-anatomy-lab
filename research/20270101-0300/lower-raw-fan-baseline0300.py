"""Rejected direct raw fan replay of same original source triangles,
for numerical comparison only. No material, contact, clinical or
release pass. Preserve all original source parent identities."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('../grid1400');G=Path('../grid0200/lower-raw-rig');P=Path('../grid0200/lower-raw');H=lambda b:hashlib.sha256(b).hexdigest();k='v59TrapLower';r=json.load(open(G/'receipt.json'));assert r['allPassed']
X=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);pa=np.arange(len(F),dtype='<u4')
for a in [30,60,90,171]:
 t=next(x for x in next(x for x in r['rawReplay']['rows']if x['angle']==a)['modes']if x['mode']=='smooth');p=G/t['positions']['name'];raw=p.read_bytes();assert H(raw)==t['positions']['sha'];V=np.frombuffer(raw,'<f8').reshape(-1,3);assert len(V)==len(X)
 name=f'lower-raw-fan-baseline-a{a}-0300';O=D/(name+'-part');O.mkdir(exist_ok=True)
 for fn,y in [('source-original',X),('source-faces',F),('faces',F),('parents',pa),('decoded',V)]:y.tofile(O/f'lower-{fn}.bin')
 q=dict(scope=__doc__,mode=name,sourceAtlasSHA=H(X.tobytes()),sourceFacesSHA=H(F.tobytes()),facesSHA=H(F.tobytes()),parentSHA=H(pa.tobytes()),decodedSHA=H(V.tobytes()),releaseReady=False);(O/'receipt.json').write_text(json.dumps(q,indent=2))
