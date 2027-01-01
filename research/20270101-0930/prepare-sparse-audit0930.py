"""Prepare compatible exact audit inputs for sparse source reconstruction;
check all original owner vertices copied byte-identical, no geometry edit."""
from pathlib import Path
import json,hashlib,shutil,numpy as np
D=Path('../grid1400');P=Path('../grid0930/upper-lip-sparse100');O=D/'upper-lip-sparse100-0930-part';O.mkdir(exist_ok=True);base=D/'upper-lip-h6-100-0930-part';r=json.load(open(base/'receipt.json'));q=json.load(open(P/'receipt.json'));H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
C=np.fromfile(D/'trap/trap-owner.u8','u1');a=np.fromfile(base/'trap-hi.bin','<f4').reshape(-1,3);b=np.fromfile(P/'trap-hi.bin','<f4').reshape(-1,3);assert np.array_equal(a[:len(C)][C!=0],b[:len(C)][C!=0])
for n in ['trap-source-original.bin','trap-source-faces.bin']:shutil.copyfile(base/n,O/n)
for n in ['hi','lo','decoded','source-mm','faces','parents']:
 name='trap-'+n+'.bin';assert H(P/name)==q['files'][name];shutil.copyfile(P/name,O/name)
for key,n in [('highSHA','hi'),('lowSHA','lo'),('decodedSHA','decoded'),('sourceMmSHA','source-mm'),('facesSHA','faces'),('parentSHA','parents')]:r[key]=H(O/('trap-'+n+'.bin'))
r.update(mode='upper-lip-sparse100-0930',vertices=q['sparseVertices'],childFaces=q['sparseFaces'],edgeViolations=q['edgeViolations'],areaViolations=q['areaViolations'],scope=q['scope'],ownerFloat32Exact=True,originalOwnerVertices=int((C!=0).sum()),releaseReady=False);(O/'receipt.json').write_text(json.dumps(r,indent=2));print('original owner targets byte exact',int((C!=0).sum()))
