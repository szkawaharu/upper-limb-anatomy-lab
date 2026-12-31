"""Actual WebKit 132-degree upper-only research comparison stock,
original H24, prior boneguard H24 and local H6. Same original source and
measured rig. Stock fallback on unsupported pose."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('../grid1400');P=D/'actual-upper132-local-1800';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();rows=[]
for mode,tag in [('original','trap-intermediate-132-1500'),('prior','trap-intermediate-132-1500-boneguard'),('local','upper132-local-h6-1800-bonecontact1800')]:
 q=D/(tag+'-part');r=json.load(open(q/'receipt.json'));assert r['ownerFloat32Exact']and r['edgeViolations']==r['areaViolations']==0
 hi=np.fromfile(q/'trap-hi.bin','<f4');lo=np.fromfile(q/'trap-lo.bin','<f4');F=np.fromfile(q/'trap-faces.bin','<u4');dec=hi.astype(float)+lo.astype(float);assert np.array_equal(dec-hi.astype(float),lo.astype(float));row=dict(mode=mode,angle=132,validAngles=[132],kind='v59TrapUpper',vertices=len(hi)//3,faces=len(F)//3,decodedSHA=H(dec.tobytes()))
 for a,b,ext,key in [('hi',hi,'bin','highSHA'),('lo',lo,'bin','lowSHA'),('f',F,'u32','facesSHA')]:
  f=f'{mode}-{a}.{ext}';(P/f).write_bytes(b.tobytes());row[a]=f;row[key]=H(b.tobytes());assert row[key]==r[key]
 assert row['decodedSHA']==r['decodedSHA'];rows.append(row)
rig={'132':next(r['bones']for r in json.load(open('../grid1500/trap-intermediate1500.json'))['rows']if r['angle']==132)}
(P/'manifest.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,rig=rig,releaseReady=False),indent=2));print([(q['mode'],q['faces'])for q in rows])
