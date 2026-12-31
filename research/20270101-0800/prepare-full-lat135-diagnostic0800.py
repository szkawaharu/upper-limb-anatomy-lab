"""Combine the common actual135 group0..6 source chart and actual135
joined slide groups7+8 on the SAME body/rig. This is a research-only
visual diagnostic even if both shape certificates pass: residual
bone/other-muscle contact and continuous/physical-device gates remain.
Do not generate a measured135 payload from artificial stages."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,sys
H=lambda b:hashlib.sha256(b).hexdigest();G=Path('../grid0700');A=Path(sys.argv[1]);B=Path(sys.argv[2]);O=Path(sys.argv[3]);O.mkdir(exist_ok=True,parents=True)
def load(P,groups):
 r=json.load(open(P/'receipt.json'));f=P.with_name(P.name[:-5]+'.npz');q=json.load(open(f.with_suffix('.json')));z=np.load(f);assert H(f.read_bytes())==q['fileSHA'] and H(z['field'].tobytes())==q['fieldSHA']==r['fieldSHA'] and q['reached']==1 and not q.get('artificialNumericalStage',False) and r['sourceGroups']==groups and r['ownerFloat32Exact'] and not(r['edgeViolations']or r['areaViolations']or r.get('roundedDegenerate',0))
 def rd(n,d,h,w):
  b=(P/(n+'.bin')).read_bytes();assert H(b)==r[h];return np.frombuffer(b,d).reshape(-1,w)
 return r,z['sourceIndices'],rd('hi','<f4','highSHA',3),rd('lo','<f4','lowSHA',3),rd('decoded','<f8','decodedSHA',3),rd('faces','<u4','facesSHA',3),rd('parents','<u4','globalParentsSHA',1).ravel()
r,I,ha,la,da,fa,pa=load(A,list(range(7)));s,J,hb,lb,db,fb,pb=load(B,[7,8]);assert len(np.unique(np.r_[I,J]))==113999 and np.array_equal(np.sort(np.r_[I,J]),np.arange(113999));assert len(np.unique(np.r_[pa,pb]))==227978 and np.array_equal(np.unique(np.r_[pa,pb]),np.arange(227978))
X=np.fromfile('/tmp/native-lat-field0200/sourceFloat32.bin','<f4').reshape(-1,3);assert not set(map(tuple,X[I])).intersection(map(tuple,X[J]))
F=np.concatenate([fa,fb+len(ha)]).astype('<u4');hi=np.concatenate([ha,hb]).astype('<f4');lo=np.concatenate([la,lb]).astype('<f4');dec=np.concatenate([da,db]).astype('<f8');assert np.array_equal(hi.astype(float)+lo.astype(float),dec)
rig=next(x['meta']['bones']for x in json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))['poses']if x['angle']==135)
hi.tofile(O/'135-slide-hi.bin');lo.tofile(O/'135-slide-lo.bin');F.tofile(O/'lat.u32')
row=dict(angle=135,mode='slide',kind='lat',f='lat.u32',fSHA=H(F.tobytes()),vertices=len(hi),faces=len(F),decodedSHA=H(dec.tobytes()),hi='135-slide-hi.bin',highSHA=H(hi.tobytes()),lo='135-slide-lo.bin',lowSHA=H(lo.tobytes()))
manifest=dict(scope=__doc__,poses={'135':{'angle':135,'bones':rig}},rows=[row],sequence=[135],altAngles=[135],guardAngle=90,modes=['slide'],sourceParentCoverage=227978,sourceVertexCoverage=113999,componentFieldSHA=[r['fieldSHA'],s['fieldSHA']],diagnosticOnly=True,releaseReady=False);(O/'manifest.json').write_text(json.dumps(manifest,indent=2));print(row,flush=True)
