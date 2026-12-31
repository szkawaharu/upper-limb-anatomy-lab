"""Same upper, middle baseline and new bone-guarded middle shape at
measured 105, exact source payloads. Independent actual comparison only."""
from pathlib import Path
import json,hashlib,numpy as np
D=Path('../grid1400');P=D/'actual-widebonefix-105-1730';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();rows=[]
for mode,k,t,stem in [('upperfit','v59TrapUpper','trap-intermediate-105-1500-rayfit1530','trap'),('full','v59TrapMiddle','middle-last-local-h2-1600-combined-adaptive1630','middle'),('fix','v59TrapMiddle','middle-last-local-h2-1600-combined-widebonefix1730','middle')]:
 q=D/(t+'-part');r=json.load(open(q/'receipt.json'));assert r['ownerFloat32Exact']and r['edgeViolations']==r['areaViolations']==0
 hi=np.fromfile(q/(stem+'-hi.bin'),'<f4');lo=np.fromfile(q/(stem+'-lo.bin'),'<f4');F=np.fromfile(q/(stem+'-faces.bin'),'<u4');dec=hi.astype(float)+lo.astype(float);assert np.array_equal(dec-hi.astype(float),lo.astype(float));row=dict(mode=mode,angle=105,validAngles=[105],kind=k,vertices=len(hi)//3,faces=len(F)//3,decodedSHA=H(dec.tobytes()))
 for a,b,ext,key in [('hi',hi,'bin','highSHA'),('lo',lo,'bin','lowSHA'),('f',F,'u32','facesSHA')]:
  f=f'{mode}-{k}-{a}.{ext}';(P/f).write_bytes(b.tobytes());row[a]=f;row[key]=H(b.tobytes());assert row[key]==r[key]
 assert row['decodedSHA']==r['decodedSHA'];rows.append(row)
rig=json.load(open(D/'actual-yaws-105-1700/manifest.json'))['rig'];(P/'manifest.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,rig=rig,releaseReady=False),indent=2));print([(q['mode'],q['kind'],q['faces'])for q in rows])
