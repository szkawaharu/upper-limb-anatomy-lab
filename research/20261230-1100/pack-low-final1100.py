"""Reproducible sparse Float32 deltas plus exact static diagnostic
receipts. High-angle and display archives remain unchanged."""
from pathlib import Path
import numpy as np,json,hashlib,zipfile
D=Path('work1100/results');P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'));a=m['files']['sourceFloat32'];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];source=np.frombuffer(b,a['dtype']).reshape(a['shape']);U={'source':source.view('<u4')}
existing={'fixed-shape':'low-fixed-local-256-01100.f32','fixed-transport':'low-humerus-all-fixed-30-1100.f32','fixed-joint32':'low-humerus-joint-fixed-321100.f32','slide-joint32':'low-humerus-joint-slide-321100.f32'}
for k,v in existing.items():U[k]=np.fromfile(D/v,'<u4').reshape(-1,3)
spec=[('fixed-original','low-fixed-01100.f32','fixed-shape'),('slide-original','low-slide-01100.f32','fixed-original'),('slide-shape','low-slide-local-256-01100.f32','fixed-shape'),('slide-transport','low-humerus-all-slide-30-1100.f32','fixed-transport'),('fixed-joint128','low-humerus-joint-fixed-1281100.f32','fixed-joint32'),('slide-joint128','low-humerus-joint-slide-1281100.f32','fixed-joint128'),('fixed-joint192','low-humerus-joint-fixed-1921100.f32','fixed-joint128'),('slide-joint192','low-humerus-joint-slide-1921100.f32','fixed-joint192'),('self-pilot','low-self-pilot-fixed1100.f32','fixed-joint32')]
rows=[]
for mode,fn,ref in spec:
 v=np.fromfile(D/fn,'<u4').reshape(-1,3);d=v^U[ref];i=np.flatnonzero(np.any(d!=0,1));p=D/(mode+'-finaldelta1100.npz');np.savez_compressed(p,index=i.astype('<u4'),xor=d[i]);rest=U[ref].copy();rest[i]^=d[i];assert np.array_equal(rest,v);U[mode]=v;rows.append({'mode':mode,'reference':ref,'rawFile':fn,'file':p.name,'positionSHA':H(v.tobytes()),'deltaSHA':H(p.read_bytes()),'changed':len(i)})
files=[r['file']for r in rows]
files+=['stock-low-receipt1100.json','low-humerus-joint-fixed1100.json','low-humerus-joint-slide1100.json','neutral-residual-shape1100.json','neutral-self-pilot1100.json','neutral-humerus-all-fixed1100.json','neutral-humerus-all-slide1100.json']
files += [f.name for pat in ['*bone1100.json','*bone-refined1100.json','*stock-neighbors1100.json','*self-sheet1100.json','low-rest-pairs-*1100.npz']for f in D.glob(pat)]
files=sorted(set(files));p=D/'neutral-final-recovery1100.zip'
with zipfile.ZipFile(p,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for f in files:z.write(D/f,f)
b=p.read_bytes();parts=[]
for i,st in enumerate(range(0,len(b),295000)):
 v=b[st:st+295000];fn=f'neutral-final-recovery1100.zip.part{i:02d}';(D/fn).write_bytes(v);parts.append({'file':fn,'sha':H(v),'bytes':len(v)})
(D/'neutral-final-recovery1100.json').write_text(json.dumps({'scope':__doc__,'sourceSHA':a['sha256'],'archiveSHA':H(b),'bytes':len(b),'parts':parts,'rows':rows,'members':[{'file':f,'sha':H((D/f).read_bytes())}for f in files],'releaseReady':False},indent=2));print('archive',len(b),H(b),len(parts),'members',len(files))
