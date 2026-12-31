"""Measured 60 upper-only + separate middle chart variants same-body
payload, original material and owner encodings. No release claim."""
from pathlib import Path
import numpy as np,json,hashlib,gzip
D=Path('../grid1400');P=D/'actual-middle-1430';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();rows=[]
def row(mode,k,hi,lo,F,q):
 hi=np.asarray(hi,'<f4');lo=np.asarray(lo,'<f4');F=np.asarray(F,'<u4');dec=hi.astype(float)+lo.astype(float);assert np.array_equal(dec-hi.astype(float),lo.astype(float));r={'mode':mode,'angle':60,'validAngles':[60],'kind':k,'vertices':len(hi)//3,'faces':len(F)//3,'decodedSHA':H(dec.tobytes())}
 for a,b,ext,key in [('hi',hi,'bin','highSHA'),('lo',lo,'bin','lowSHA'),('f',F,'u32','facesSHA')]:
  file=f'{mode}-{k}-{a}.{ext}';(P/file).write_bytes(b.tobytes());r[a]=file;r[key]=H(b.tobytes());assert r[key]==q[key]
 assert r['decodedSHA']==q['decodedSHA'];rows.append(r)
p=D/'trap-sampled-60-part';q=json.load(open(p/'receipt.json'));row('upper','v59TrapUpper',np.fromfile(p/'trap-hi.bin','<f4'),np.fromfile(p/'trap-lo.bin','<f4'),np.fromfile(p/'trap-faces.bin','<u4'),q)
for mode,tag in [('midguide','middle-separate-a60-h16-1430-ray0.25'),('midguard','middle-separate-a60-h16-1430-ray0.25-boneguard1430')]:
 p=D/(tag+'-part');q=json.load(open(p/'receipt.json'));assert q['ownerFloat32Exact'] and q['edgeViolations']==q['areaViolations']==0
 row(mode,'v59TrapMiddle',np.fromfile(p/'middle-hi.bin','<f4'),np.fromfile(p/'middle-lo.bin','<f4'),np.fromfile(p/'middle-faces.bin','<u4'),q)
r=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));rig=next(x['meta']['bones']for x in r['poses']if x['angle']==60)
(P/'manifest.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'rig':{'60':rig},'releaseReady':False},indent=2));print([(x['mode'],x['kind'],x['faces'])for x in rows])
