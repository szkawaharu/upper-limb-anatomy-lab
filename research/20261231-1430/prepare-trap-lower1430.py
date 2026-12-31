"""Measured 0/30/60/90 upper trapezius exact source-conforming chart,
separate geometry for each measured rig, no extrapolation or release."""
from pathlib import Path
import numpy as np,json,hashlib,gzip
D=Path('../grid1400');P=D/'actual-trap-lower';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();rows=[]
for angle in [0,30,60,90]:
 d=D/f'trap-sampled-{angle}-part';q=json.load(open(d/'receipt.json'));assert q['ownerFloat32Exact'] and not(q['edgeViolations']or q['areaViolations']or q['sourceRoundedDegenerateFaces']or q['posedRoundedDegenerateFaces'])
 hi=np.fromfile(d/'trap-hi.bin','<f4');lo=np.fromfile(d/'trap-lo.bin','<f4');F=np.fromfile(d/'trap-faces.bin','<u4');dec=hi.astype(float)+lo.astype(float);assert np.array_equal(dec-hi.astype(float),lo.astype(float))
 r={'mode':'sampled','angle':angle,'validAngles':[angle],'kind':'v59TrapUpper','vertices':len(hi)//3,'faces':len(F)//3,'decodedSHA':H(dec.tobytes())}
 for k,a,ext,key in [('hi',hi,'bin','highSHA'),('lo',lo,'bin','lowSHA'),('f',F,'u32','facesSHA')]:
  file=f'sampled-{angle}-{k}.{ext}' if k!='f' else 'shared-f.u32';p=P/file
  if p.exists():assert p.read_bytes()==a.tobytes()
  else:p.write_bytes(a.tobytes())
  r[k]=file;r[key]=H(a.tobytes());assert r[key]==q[key]
 assert r['decodedSHA']==q['decodedSHA'];rows.append(r)
r=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));rig={str(a['angle']):a['meta']['bones'] for a in r['poses'] if a['angle'] in [0,30,60,90]};assert len(rig)==4
(P/'manifest.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'rig':rig,'releaseReady':False},indent=2))
print('trap lower render source identity',[(r['angle'],r['vertices'],r['faces'])for r in rows])
