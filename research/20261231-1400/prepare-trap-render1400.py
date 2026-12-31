"""Exact actual upper trapezius 135 source/field display payload, plus
historical cut and ordinary stock control. No release claim."""
from pathlib import Path
import numpy as np,json,hashlib,gzip
D=Path('../grid1400');P=D/'actual-trap';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();rows=[]
def row(name,hi,lo,F):
 hi=np.asarray(hi,'<f4');lo=np.asarray(lo,'<f4');F=np.asarray(F,'<u4');dec=hi.astype(float)+lo.astype(float);assert np.array_equal(dec-hi.astype(float),lo.astype(float));r={'mode':name,'angle':135,'validAngles':[135,171],'kind':'v59TrapUpper','vertices':len(hi),'faces':len(F),'decodedSHA':H(dec.tobytes())}
 for k,a,ext,key in [('hi',hi,'bin','highSHA'),('lo',lo,'bin','lowSHA'),('f',F,'u32','facesSHA')]:
  file=f'{name}-{k}.{ext}';(P/file).write_bytes(a.tobytes());r[k]=file;r[key]=H(a.tobytes())
 return r
F0=np.fromfile(D/'trap/trap-faces.u32','<u4').reshape(-1,3);V0=np.fromfile(D/'trap-extra/ribcurl-cut-12-4-135.f32','<f4').reshape(-1,3);rows.append(row('old-cut',V0,np.zeros_like(V0),F0))
for k,name in [('trap-ambient-h24-p001-w0','ambient'),('trap-ambient-h24-p001-w0-boneguard','boneguard'),('trap-ambient-h24-p001-w0-boneguard-neighbor','neighbor')]:
 d=D/(k+'-part');q=json.load(open(d/'receipt.json'));assert q['ownerFloat32Exact'] and not(q['edgeViolations']or q['areaViolations']or q['sourceRoundedDegenerateFaces']or q['posedRoundedDegenerateFaces'])
 a=row(name,np.fromfile(d/'trap-hi.bin','<f4').reshape(-1,3),np.fromfile(d/'trap-lo.bin','<f4').reshape(-1,3),np.fromfile(d/'trap-faces.bin','<u4').reshape(-1,3))
 for key in ['highSHA','lowSHA','facesSHA','decodedSHA']:assert a[key]==q[key]
 rows.append(a)
r=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));rig=next(a['meta']['bones']for a in r['poses']if a['angle']==135);rig171=next(a['meta']['bones']for a in r['poses']if a['angle']==171);assert rig['clavicle']==rig171['clavicle'];(P/'manifest.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'rig':{'135':rig,'171':rig171},'releaseReady':False},indent=2))
print('trap actual render source identity',[(r['mode'],r['vertices'],r['faces'])for r in rows])
