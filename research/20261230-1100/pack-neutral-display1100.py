"""Exact source-relative sparse XOR recovery of selected neutral diagnostic
meshes. No geometry, contact, or release approval."""
from pathlib import Path
import numpy as np,json,hashlib,zipfile
P=Path('/tmp/native-lat-field0200');D=Path('work1100/results');H=lambda x:hashlib.sha256(x).hexdigest();m=json.load(open(P/'manifest.json'));a=m['files']['sourceFloat32'];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];source=np.frombuffer(b,a['dtype']).reshape(a['shape']);u={'source':source.view('<u4')};rows=[]
candidates=[('fixed-shape','low-fixed-local-256-01100.f32','source'),('fixed-transport','low-humerus-all-fixed-30-1100.f32','fixed-shape'),('fixed-joint32','low-humerus-joint-fixed-321100.f32','fixed-transport'),('slide-joint32','low-humerus-joint-slide-321100.f32','fixed-joint32')]
for mode,fn,ref in candidates:
 v=np.fromfile(D/fn,'<f4').reshape(-1,3);assert v.shape==source.shape;d=v.view('<u4')^u[ref];i=np.flatnonzero(np.any(d!=0,1));p=D/(mode+'-delta1100.npz');np.savez_compressed(p,index=i.astype('<u4'),xor=d[i]);z=u[ref].copy();z[i]^=d[i];assert np.array_equal(z,v.view('<u4'));u[mode]=z;rows.append({'mode':mode,'reference':ref,'file':p.name,'deltaSHA':H(p.read_bytes()),'positionSHA':H(v.tobytes()),'vertices':len(v),'changed':len(i)})
p=D/'neutral-display-recovery1100.zip'
with zipfile.ZipFile(p,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for r in rows:z.write(D/r['file'],r['file'])
b=p.read_bytes();parts=[]
for i,st in enumerate(range(0,len(b),295000)):
 v=b[st:st+295000];fn=f'neutral-display-recovery1100.zip.part{i:02d}';(D/fn).write_bytes(v);parts.append({'file':fn,'sha':H(v),'bytes':len(v)})
(D/'neutral-display-candidates1100.json').write_text(json.dumps({'scope':__doc__,'sourceSHA':a['sha256'],'archiveSHA':H(b),'bytes':len(b),'parts':parts,'rows':rows,'releaseReady':False},indent=2));print(len(b),H(b),len(parts),rows)
