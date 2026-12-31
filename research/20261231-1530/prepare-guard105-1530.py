"""Exact source-preserving 105 upper rayfit and separate middle guard
comparison. Candidate geometry only on exact measured rig, never live."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('../grid1400');G=Path('../grid1500');P=D/'actual-guard105-1530';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();rows=[]
for mode,k,tag,stem in [('upper','v59TrapUpper','trap-intermediate-105-1500','trap'),('upperfit','v59TrapUpper','trap-intermediate-105-1500-rayfit1530','trap'),('bothguard','v59TrapMiddle','middle-separate-a105-h16-1530-ray1-boneguard1530','middle')]:
 p=D/(tag+'-part');q=json.load(open(p/'receipt.json'));assert q['ownerFloat32Exact']and q['edgeViolations']==q['areaViolations']==0
 hi=np.fromfile(p/(stem+'-hi.bin'),'<f4');lo=np.fromfile(p/(stem+'-lo.bin'),'<f4');F=np.fromfile(p/(stem+'-faces.bin'),'<u4');dec=hi.astype(float)+lo.astype(float);assert np.array_equal(dec-hi.astype(float),lo.astype(float));r={'mode':mode,'angle':105,'validAngles':[105],'kind':k,'vertices':len(hi)//3,'faces':len(F)//3,'decodedSHA':H(dec.tobytes())}
 for a,b,ext,key in [('hi',hi,'bin','highSHA'),('lo',lo,'bin','lowSHA'),('f',F,'u32','facesSHA')]:
  file=f'{mode}-{k}-{a}.{ext}';(P/file).write_bytes(b.tobytes());r[a]=file;r[key]=H(b.tobytes());assert r[key]==q[key]
 assert r['decodedSHA']==q['decodedSHA'];rows.append(r)
r=json.load(open(G/'trap-intermediate1500.json'));rig=next(x['bones']for x in r['rows']if x['angle']==105)
(P/'manifest.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'rig':{'105':rig},'releaseReady':False},indent=2));print([(x['mode'],x['kind'],x['faces'])for x in rows])
