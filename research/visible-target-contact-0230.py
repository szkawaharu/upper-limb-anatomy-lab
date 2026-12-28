"""Source-relative exact triangle contact diagnostic confined to the actual
visible source faces previously traced from ordinary 90-degree same-body
WebKit screenshots. All 17 current surfaces, refined upper trapezius and
middle/posterior deltoid included. Counts are numerical, not clinical."""
from pathlib import Path as P
import json,base64,zlib
import numpy as np
code=P('research/contact-context-0130.py').read_text();exec(compile(code[:code.index("for n,m in [('v58Levator'")],"exact 90 inputs","exec"))
bcode=P('research/ant-bonecut-contact-0130.py').read_text();a=bcode.index('def broad(');b=bcode.index('allfaces=np.arange',a);exec(compile(bcode[a:b],'pair subset','exec'))
W=P('test-results/v077-visible-target-contact-0230');W.mkdir(parents=True,exist_ok=True)
manifest=J(R/'v077-20261229-0200-visual-op-manifest.json');raw=zlib.decompress(base64.b64decode(''.join((R/p).read_text()for p in manifest['parts'])));assert H(raw)==manifest['payloadSha256'];pack=json.loads(raw);q=next(f for f in pack['files']if f['name']=='visible-target-attribution.json');b=zlib.decompress(base64.b64decode(q['data']));assert H(b)==q['sha256'];targetData=json.loads(b);targets={x['id']:np.asarray(x['faceIndices'],int)for x in targetData['rows']}
out={'scope':__doc__,'sourceArtifact':18059720821,'targetProofSHA':manifest['payloadSha256'],'sourceReceiptSHA':H((A/'receipt.json').read_bytes()),'rows':[],'releaseReady':False}
for id,T in targets.items():
 X,F,Q,C=regs[id];assert T.max()<len(F);target={'id':id,'faces':len(T),'pins':int(C[np.unique(F[T])].sum()),'targetFaceIds':T.tolist(),'pairs':[]}
 for k,(Y,G,U,D)in regs.items():
  if k==id:continue
  a,au=hits(X,F,Y,G,T);b,bu=hits(Q,F,U,G,T);new=b-a;unknown=(bu-b)-(au-a);ia=np.unique([i for i,j in new]).astype(int);ib=np.unique([j for i,j in new]).astype(int);ij=np.asarray(sorted(new),int).reshape(-1,2)
  p={'other':k,'sourcePairs':len(a),'posePairs':len(b),'newPairs':len(new),'removedPairs':len(a-b),'newUnknown':len(unknown),'newTargetFaces':len(ia),'newOppFaces':len(ib),'sourceAreaTargetMm2':float(area(X,F)[ia].sum()),'sourceAreaOppMm2':float(area(Y,G)[ib].sum()),'newPairsTargetAllFixed':int(C[F[ij[:,0]]].all(1).sum()),'newPairsOppAllFixed':int(D[G[ij[:,1]]].all(1).sum()),'newPairsBothAllFixed':int((C[F[ij[:,0]]].all(1)&D[G[ij[:,1]]].all(1)).sum()),'newTargetFaceIds':ia.tolist(),'newOppFaceIds':ib.tolist()};target['pairs'].append(p)
  if new or unknown:print('VISIBLE_PAIR',id,json.dumps({key:v for key,v in p.items()if not key.endswith('Ids')},separators=(',',':')),flush=True)
 out['rows'].append(target);(W/'receipt.json').write_text(json.dumps(out,indent=2))
out['complete']=len(out['rows'])==3 and all(len(x['pairs'])==16 for x in out['rows']);(W/'receipt.json').write_text(json.dumps(out,indent=2));assert out['complete'];print('VISIBLE_CONTACT_COMPLETE',json.dumps([{'id':x['id'],'newPairs':sum(p['newPairs']for p in x['pairs']),'uncertain':sum(p['newUnknown']for p in x['pairs'])}for x in out['rows']]))
