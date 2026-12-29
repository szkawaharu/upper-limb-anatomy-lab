from pathlib import Path as P
import numpy as np,json,hashlib
H=lambda b:hashlib.sha256(b).hexdigest()
D=next(x.parent for x in P('/tmp/iterate1530').rglob('receipt.json'));r=json.load(open(D/'receipt.json'));row=r['last'];p=D/row['name'];assert H(p.read_bytes())==row['sha256'];q=np.load(p)
B=next(x.parent for x in P('/tmp/depth1530').rglob('receipt.json'));source=np.load(B/'depth-diagnostic.npz')
Y=q['positionsMm'];F=q['faces'];fixed=q['fixed'];assert np.array_equal(F,source['trapFaces']) and np.array_equal(fixed,source['trapFixed']) and np.array_equal(Y[fixed],source['trapPoseMm'][fixed])
V=(Y*.00555).astype('<f4');V0=(source['trapPoseMm']*.00555).astype('<f4');F=np.asarray(F,dtype='<u4')
assert H(V0.tobytes())=='5ec0c89977e7cf03b9dfa73fcd560cfecd188e23bdc8114d6212540a0a5211ba'
assert H(F.tobytes())=='e85169af3be9532e11457667d83bc119d968095879e87f2d2b1ab03e2cb1def3'
assert np.array_equal(V[fixed],V0[fixed]);O=P('/tmp/visual1530');O.mkdir(exist_ok=True)
(O/'trap90-iterated.f32').write_bytes(V.tobytes());(O/'receipt.json').write_text(json.dumps({'kind':'trap','vertices':len(V),'faces':len(F),'vSHA':H(V.tobytes()),'fSHA':H(F.tobytes()),'fixed':int(fixed.sum()),'changedVertices':int(np.any(V!=V0,axis=1).sum()),'candidateNPZsha':row['sha256']},indent=2))
print('ITERATED_VISUAL_INPUT', (O/'receipt.json').read_text().replace('\n',' '),flush=True)
