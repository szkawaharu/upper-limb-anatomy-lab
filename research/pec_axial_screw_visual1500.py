"""Prepare actual shared union, raw comparisons and unchanged minor source parts."""
from pathlib import Path as P
import numpy as np,json,hashlib
O=P('/tmp/axial-screw-visual1500');O.mkdir(exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
U=folder('field1430');R=json.load(open(U/'receipt.json'));rawRoot=folder('raw1430');G=folder('gap1430');g=json.load(open(G/'receipt.json'));fr=next(x for x in g['frames']if x['pose']['tag']=='plane90')
names=['v60PecStern','v60PecAbd','v60PecClav'];payload={}
def put(variant,k,positions,faces,minor=None):
 p=O/(variant+'-'+k+'.f32');f=O/(variant+'-'+k+'.u32');p.write_bytes((positions*.00555).astype('<f4').tobytes());f.write_bytes(faces.astype('<u4').tobytes());payload[variant+'/'+k]={'pos':p.name,'face':f.name,'posSHA':H(p.read_bytes()),'faceSHA':H(f.read_bytes()),'vertices':len(positions),'faces':len(faces),'minorIncluded':minor}
for row in [r for r in R['rows'] if r['variant']=='shapeBias']:
 for x in row['files']:
  f=U/x['name'];assert H(f.read_bytes())==x['sha256'];q=np.load(f);assert len(q['positionsMm'])==x['vertices']and len(q['faces'])==x['faces'];put(x['variant'],x['id'],q['positionsMm'],q['faces'],x['minorIncluded'])
S=folder('screw1500');receipt=json.load(open(S/'receipt.json'))
for x in receipt['files']:
 if 'variant' not in x:continue
 f=S/x['name'];assert H(f.read_bytes())==x['sha256'];q=np.load(f);assert len(q['positionsMm'])==x['vertices']and len(q['faces'])==x['faces'];put(x['variant'],x['id'],q['positionsMm'],q['faces'],x['minorIncluded'])
Q=folder('rawunion1430')/'raw-principal-union.npz';assert H(Q.read_bytes())=='632c07d01df32c4ffc6da19b40ba6d94194d1ee7b06ef6f8508eec0abb6a35a0';q=np.load(Q);V,vm=np.unique(q['positionsMm'],axis=0,return_inverse=True);F=vm[q['faces']];reg=q['region']
for i,k in enumerate(names):
 d=np.load(rawRoot/k/'source-raw-and-lift.npz');raw=d['positionsMm'];fs=d['faces'];put('neutralRaw',k,raw,fs)
 if i==1:major=np.arange(len(raw))
 else:major=np.load(next(P('/tmp/'+('stern'if i==0 else'clav')).rglob('quality-exact-tets.npz')))['rawMajorIndices']
 mask=np.ones(len(raw),bool);mask[major]=False;mids=np.flatnonzero(mask);mf=fs[mask[fs].all(1)];rem=np.full(len(raw),-1,int);rem[mids]=np.arange(len(mids))
 ff=F[reg==i];ids=np.unique(ff);mp=np.full(len(V),-1,int);mp[ids]=np.arange(len(ids));put('neutralUnion',k,np.vstack([V[ids],raw[mids]]),np.vstack([mp[ff],rem[mf]+len(ids)]),len(mf))
assert len(payload)==18
(O/'payload.json').write_text(json.dumps({'pose':fr['pose']['nominal'],'payload':payload}))
