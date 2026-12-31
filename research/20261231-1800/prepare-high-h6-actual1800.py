"""Four measured upper-only H24/H6 research endpoints, same source owners
and full-body stock comparison. Custom local results not continuous."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('../grid1400');P=D/'actual-high-h6-1800';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();rows=[];rig={}
r=json.load(open('../grid1500/rig-dense-current1500.json'))
for angle,base,cand in [(125,'trap-intermediate-125-1500','upper125-local-h6-transfer1800-onsetfix1800'),(130,'trap-intermediate-130-1500','upper130-local-h6-transfer1800'),(135,'trap-ambient-h24-p001-w0-boneguard-neighbor','upper135-local-h6-transfer1800'),(171,'trap-ambient-h24-p001-w0-boneguard-neighbor','upper135-local-h6-transfer1800')]:
 rig[str(angle)]=next(q['bones']for q in r['rows']if q['angle']==angle)
 for mode,t in [('original',base),('local',cand)]:
  p=D/(t+'-part');q=json.load(open(p/'receipt.json'));assert q['ownerFloat32Exact']and q['edgeViolations']==q['areaViolations']==0
  hi=np.fromfile(p/'trap-hi.bin','<f4');lo=np.fromfile(p/'trap-lo.bin','<f4');F=np.fromfile(p/'trap-faces.bin','<u4');dec=hi.astype(float)+lo.astype(float);assert np.array_equal(dec-hi.astype(float),lo.astype(float));row=dict(mode=mode,angle=angle,validAngles=[angle],kind='v59TrapUpper',vertices=len(hi)//3,faces=len(F)//3,decodedSHA=H(dec.tobytes()))
  for k,b,ext,key in [('hi',hi,'bin','highSHA'),('lo',lo,'bin','lowSHA'),('f',F,'u32','facesSHA')]:
   name=f'{mode}-{t}-{k}.{ext}';(P/name).write_bytes(b.tobytes());row[k]=name;row[key]=H(b.tobytes());assert q[key]==row[key]
  assert row['decodedSHA']==q['decodedSHA'];rows.append(row)
(P/'manifest.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,rig=rig,releaseReady=False),indent=2));print([(q['angle'],q['mode'],q['faces'])for q in rows])
