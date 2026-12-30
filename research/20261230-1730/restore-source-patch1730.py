"""Restore source patch relative to exact 16:30 plus registry. Verify
full source face/parent/used/exact identities; no missing geometry
is reconstructed from guesses."""
from pathlib import Path
import numpy as np,json,gzip,zipfile,io,hashlib,sys
B=Path('work1630plus/expanded-source');R=Path(sys.argv[1])if len(sys.argv)>1 else Path('work1730');D=Path(sys.argv[2])if len(sys.argv)>2 else Path('work1730patch/expanded-source');D.mkdir(parents=True,exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(R/'source-patch1730.json'));old=np.load(B/'compact-common-partition1200.npz');orec=json.load(open(B/'compact-common-partition1200.json'));assert orec['facesSHA']==r['oldFacesSHA'] and orec['parentSHA']==r['oldParentSHA'] and orec['usedSHA']==r['oldUsedSHA'] and orec['sourceExactSHA']==r['oldExactSHA']
parts=[]
for q in r['parts']:
 b=(R/q['file']).read_bytes();assert H(b)==q['sha256'];parts.append(b)
b=b''.join(parts);assert H(b)==r['archiveSHA'];z=zipfile.ZipFile(io.BytesIO(b));p=np.load(io.BytesIO(z.read('patch.npz')));rec=json.loads(z.read('compact-receipt.json'));common=json.loads(z.read('common-receipt.json'));F=old['faces'];changed=p['changed'];offset=p['offsets'];rep=p['replacement'];FF=[];line=[];k=0
for j in range(len(F)):
 if k<len(changed)and changed[k]==j:
  d=rep[offset[k]:offset[k+1]];FF.extend(d);line.extend([j]*len(d));k+=1
 else:FF.append(F[j]);line.append(j)
FF=np.asarray(FF,dtype='<u4');line=np.asarray(line,dtype='<u4');parent=old['parent'][line];used=np.r_[old['used'],p['usedAppend']];src=np.r_[old['source'],p['sourceAppend']]
assert H(FF.tobytes())==r['newFacesSHA']and H(parent.tobytes())==r['newParentSHA']and H(used.tobytes())==r['newUsedSHA'];assert H(src[:len(old['source'])].tobytes())==H(old['source'].tobytes())
exact=json.loads(gzip.decompress((B/'common-source-partition1200-exact.json.gz').read_bytes()))+json.loads(z.read('exact-append.json'));raw=json.dumps(exact,separators=(',',':')).encode();assert H(raw)==r['newExactSHA'];gz=gzip.compress(raw,mtime=0);common['exactCoordinatesGzipSHA']=H(gz);common['exactCoordinatesDecodedSHA']=H(raw)
(D/'common-source-partition1200-exact.json.gz').write_bytes(gz);(D/'common-source-partition1200.json').write_text(json.dumps(common,indent=2));(D/'compact-common-partition1200.json').write_text(json.dumps(rec,indent=2));np.savez_compressed(D/'compact-common-partition1200.npz',parent=parent,tet=old['tet'][line],localTet=p['localTet'],source=src,used=used,faces=FF)
for m in ['fixed','slide']:
 oldf=np.load(B/f'conforming-common-{m}1200-diagnostic.npz');src64=np.r_[oldf['source64'],p['source64Append']];sr=np.r_[oldf['sourceRound'],p['sourceRoundAppend']];assert np.array_equal(sr[used],src);np.savez_compressed(D/f'conforming-common-{m}1200-diagnostic.npz',source64=src64,sourceRound=sr)
print('verified restored',len(used),len(FF),r['newExactSHA'])
