"""Fast cold recovery for exact high135 contact guard inputs ONLY.
Prerequisite verified H4 payload (CI52943208312 artifact18321310891),
canonical original trap and neighbor raw source reconstructed from pinned
atlas. Exact shape and pin receipts are prior certificates; no new claim.
No need to rebuild full H4/H6 partitions solely for posterior contacts."""
from pathlib import Path
import json,hashlib,numpy as np,zstandard as z,os
D=Path(os.environ.get('HIGH_CONTACT_ROOT','../grid1400'));R=Path('research/20261231-1930');P=D/'actual-middle-high4-1830';H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'));q=json.load(open(R/'high135-contact-cache1930.json'))
def write_checked(path,b):
 if path.exists():assert path.read_bytes()==b,path
 else:path.write_bytes(b)
for x in q['rows']:
 prefix=x['prefix'];tag=x['tag'];O=D/(tag+'-part');O.mkdir(exist_ok=True);r=json.load(open(R/(prefix+'-high135-part-receipt1930.json')))
 row=next(i for i in m['rows']if i['kind']==('v59TrapUpper'if prefix=='trap'else'v59TrapMiddle') and i['mode']==('upper'if prefix=='trap'else'final'))
 assert r['ownerFloat32Exact']and r['edgeViolations']==r['areaViolations']==0
 b=(R/x['countFile']).read_bytes();assert H(b)==x['countSHA'];n=np.frombuffer(z.ZstdDecompressor().decompress(b),'<u2');assert len(n)==x['sourceParents']and n.min()>0
 pp=np.repeat(np.arange(len(n),dtype='<u4'),n);assert len(pp)==x['childFaces']and H(pp.tobytes())==x['parentSHA']==r['parentSHA'];write_checked(O/(prefix+'-parents.bin'),pp.tobytes())
 vals=[]
 for k,h,name,t in [('hi','highSHA','hi','<f4'),('lo','lowSHA','lo','<f4'),('f','facesSHA','faces','<u4')]:
  b=(P/row[k]).read_bytes();assert H(b)==row[h]==r[h];vals.append(np.frombuffer(b,t));write_checked(O/f'{prefix}-{name}.bin',b)
 v=vals[0].astype('<f8')+vals[1];assert H(v.tobytes())==r['decodedSHA']==row['decodedSHA'];write_checked(O/(prefix+'-decoded.bin'),v.tobytes())
 if prefix=='trap':
  for name,key in [('trap-rest-mm.f64','sourceSHA'),('trap-faces.u32','sourceFacesSHA')]:assert H((D/'trap'/name).read_bytes())==r[key]
 else:
  S=D/'neighbor-raw1430'
  for source,dst,key in [('v59TrapMiddle-rawAtlas.bin','middle-source-original.bin','sourceAtlasSHA'),('v59TrapMiddle-faces.bin','middle-source-faces.bin','sourceFacesSHA')]:
   b=(S/source).read_bytes();assert H(b)==r[key];write_checked(O/dst,b)
 
 if (O/'receipt.json').exists():assert all(json.load(open(O/'receipt.json'))[k]==r[k]for k in r if k!='seconds')
 else:(O/'receipt.json').write_text(json.dumps(r,indent=2));print('byte verified contact inputs',tag)
