"""Independent cold reconstruction of final 116 native rows from only
qualified portable bit-delta references and exact original source bytes;
compare prior local chart only after reconstruction. No new anatomy proof."""
from pathlib import Path as P
import numpy as np,json,hashlib,base64,zlib
W7=P('recovery1228-0700/work');W8=P('recovery1228-0730/work');W9=P('recovery1228-0800/work')
H=lambda b:hashlib.sha256(b).hexdigest();J=lambda p:json.loads(p.read_text())
files={'closed':W9/'closed-lat-qualified-portable.json','prior':W8/'late-join-qualified-portable.json','linear':W8/'linear-bridge-qualified-portable.json','right':W8/'right-strong-partial-portable.json','0030-parent':W7/'v077-20261228-0030-lat-two-degree-stronger-qualified-portable.json','0700-partial':W7/'lat-partial-2degree-portable.json'}
expected={'closed':'ece430a489c3522380874df46fada1a3b34454f126f105290f0ae592a061a25d','prior':'38596d73f50e4ba7b59a9f93f4fe2528f6a6b332e083dcc2695ddb941ef6ad09','linear':'7656bddb679b1d0af69c8dc104daeae860541c65aa8aca638febfcf03b4af21f','right':'7dff9a1796b9039d51ae5dd0269a0a898e9c043bf430312dea3067d05b7a4f41','0700-partial':'6abfb8d4844c9caf8b6e7292ed658fc1f704186fd6fbd5191d2dec8e57dd1900'}
docs={}
for k,p in files.items():
 raw=p.read_bytes()
 if k in expected:assert H(raw)==expected[k]
 docs[k]=J(p)
rows={k:{x['angle']:x for x in r['rows']}for k,r in docs.items()}
srcdir={}
for d in [W7/'lat-stock',W7/'lat-adaptive-stock',W9/'lat-stock']:
 for r in J(d/'receipt.json')['poses']:srcdir.setdefault(r['angle'],(d,r['files']['v59Lat']))
def replay(table,e,q):
 r=rows[table][e];assert H(q.tobytes())==r['stockSHA']
 if 'data' in r:
  d=np.frombuffer(zlib.decompress(base64.b64decode(r['data'])),'<u4').reshape(-1,4);assert len(d)==r['changed'];assert len(np.unique(d[:,0]))==len(d);v=q.copy();v[d[:,0]]=d[:,1:]
 else:v=replay(r['source'],e,q)
 assert H(v.tobytes())==r['candidateSHA'];return v
out=[];receipts=[]
for r in docs['closed']['rows']:
 e=r['angle'];d,f=srcdir[e];raw=(d/f['name']).read_bytes();assert H(raw)==f['sha']==r['stockSHA'];q=np.frombuffer(raw,'<u4').reshape(-1,3);v=replay('closed',e,q)
 out.append(v.view('<f4'));receipts.append(dict(angle=e,stockSHA=r['stockSHA'],candidateSHA=H(v.tobytes()),changed=int((q!=v).any(1).sum())))
Y=np.stack(out);assert len(Y)==116
# Only after replay, independently compare every local expected byte.
p=np.load(W8/'late-join.npz');z=np.load(W9/'short-fade.npz');expect=np.concatenate([p['nodesWorldFloat32'],z['nodesWorldFloat32'][1:]])
assert Y.tobytes()==expect.tobytes();assert receipts[0]['stockSHA']==receipts[0]['candidateSHA']and receipts[-1]['stockSHA']==receipts[-1]['candidateSHA']
(W9/'closed-replay-result.json').write_text(json.dumps(dict(scope=__doc__,allExact=True,knots=len(Y),bitSHA=H(Y.tobytes()),sources={k:H(p.read_bytes())for k,p in files.items()},rows=receipts,releaseReady=False),indent=2))
print('COMPLETE',len(Y),H(Y.tobytes()))
