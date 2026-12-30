"""Exact historical trap source class invariance + previous reproduced mutual
contact pair identities show why one-muscle-only repair cannot satisfy the
shared model, at sampled 30/60 poses. No anatomical measurement claim."""
import json,hashlib,numpy as np
from pathlib import Path
D=Path('work0300');R=Path('/tmp/stock-trap0300');A=D/'payload';F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);C=np.fromfile(A/'trap-owner.u8','u1');H=lambda b:hashlib.sha256(b).hexdigest()
rows=[]
for a in (30,60):
 p=json.load(open(D/f'contacts-candidate-{a}/receipt.json'))
 for q in p['rows']:
  k=q['muscle'];pairs=np.array([[i,j]for i,j,*_ in q['newWitnesses']],int).reshape(-1,2)
  if not len(pairs):continue
  G=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');pin=(C[F[pairs[:,0]]]!=0).all(1);w0=w[G[pairs[:,1]]];fixed=((w0==0)|(w0==1))
  rows.append({'angle':a,'muscle':k,'sourceSeparatedPairs':len(pairs),'trapFullyFixed':int(pin.sum()),'trapFullyFixedFaceIds':np.unique(pairs[pin,0]).tolist(),'witnessPairs':pairs[pin].tolist(),'trapFixedOwnerClasses':sorted(set(map(int,C[F[pairs[pin,0]]].ravel()))),'neighborFixedCornersOnPinnedTrap':np.bincount(fixed[pin].sum(1),minlength=4).tolist(),'neighborWeightsRange':(float(np.min(w0[pin])),float(np.max(w0[pin])))if pin.any()else None,'bothFullyFixed':int((pin&fixed.all(1)).sum()),'neighborFreeVertices':np.unique(G[pairs[pin,1]])[~np.isin(np.unique(G[pairs[pin,1]]),np.flatnonzero((w==0)|(w==1)))].tolist()})
out={'scope':__doc__,'classesSHA':H(C.tobytes()),'facesSHA':H(F.tobytes()),'rows':rows,'releaseReady':False};(D/'results/pin-conflict0300.json').write_text(json.dumps(out,indent=2));print([(x['angle'],x['muscle'],x['trapFullyFixed'],x['trapFixedOwnerClasses'],len(x['neighborFreeVertices']))for x in rows])
