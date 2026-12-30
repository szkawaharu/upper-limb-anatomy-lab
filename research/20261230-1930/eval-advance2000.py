"""Exact actual source evaluation of base main/local plus additive
fine displacement, without storing rounded intermediate map coordinates.
Fine zero displacement must preserve old vertex decoded positions exactly."""
from pathlib import Path
import numpy as np,json,pickle,hashlib,sys,time,math
D=Path('work2000advance');A=Path('work1730ext');P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();m=sys.argv[1];tag=sys.argv[2];a=float(sys.argv[3]);O=D/f'{tag}-pose-{a:g}';O.mkdir(exist_ok=True);rec=json.load(open(D/'chart-receipt.json'))
def read(k,sha):
 b=(D/k).read_bytes();assert H(b)==rec[sha];return b
base=pickle.loads(read('base-chart.pkl','baseChartSHA'));fine=pickle.loads(read('fine-chart.pkl','fineChartSHA'));Z=np.frombuffer(read('source-world.bin','sourceWorldSHA'),'<f8').reshape(-1,3).copy();assert len(base)==len(fine)==len(Z)
def ig(W):
 flat=W.reshape(-1,3);rat=[float(x).as_integer_ratio()for x in flat.ravel()];den=max(y for x,y in rat);assert all(den%y==0 for x,y in rat)
 return([tuple(rat[3*j+i][0]*(den//rat[3*j+i][1])for i in range(3))for j in range(len(flat))],den)
g=[];hashes={}
for k in ['main','local']:
 f=D/f'{tag}-field-{m}-{a:g}-{k}.npz';q=np.load(f if f.exists() else D/f'field-{m}-{a:g}-{k}.npz');g.append(ig(q['mapped']));hashes[k]=H(q['mapped'].tobytes())
 if k=='main':owner=q['position']
q=np.load(D/f'{tag}-fine-{m}-{a:g}.npz');g.append(ig(q['displacement']));hashes['fineDisplacement']=H(q['displacement'].tobytes())
def rat(row):
 t,ids,w,wd=row;ints,gd=g[t];n0,n1,n2,n3=[ints[i]for i in ids];w0,w1,w2,w3=w
 return(tuple(w0*n0[k]+w1*n1[k]+w2*n2[k]+w3*n3[k]for k in range(3)),wd*gd)
t=time.time()
for j,row in enumerate(base):
 if row is None:
  assert fine[j] is None;continue
 b,bd=rat(row);f=fine[j]
 if f is not None:
  c,cd=rat(f);gcd=math.gcd(bd,cd);x=cd//gcd;y=bd//gcd;b=tuple(b[k]*x+c[k]*y for k in range(3));bd*=x
 Z[j]=[v*111/(bd*20000)for v in b]
hi=Z.astype('<f4');lo=(Z-hi.astype(float)).astype('<f4');v=hi.astype(float)+lo.astype(float);assert np.all(lo.astype(float)-(v-hi.astype(float))==0)
r=json.load(open(P/'manifest.json'))
def rd(k):
 q=r['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');sel=owners!=1 if m=='slide'else np.ones(len(pins),bool);assert np.array_equal(hi[pins[sel]],owner[pins[sel]])
if tag=='zero':
 ref=np.fromfile(A/'zero-pose-0.75'/f'{m}-decoded.bin','<f8').reshape(-1,3);assert np.array_equal(v[:len(ref)],ref)
for l,x in [('hi',hi),('lo',lo),('decoded',v),('f64eval',Z)]:x.tofile(O/f'{m}-{l}.bin')
r={'scope':__doc__,'angle':a,'mode':m,'gridSHA':hashes,'sourceSHA':r['files']['sourceFloat32']['sha256'],'facesSHA':rec['facesSHA'],'vertices':len(v),'highSHA':H(hi.tobytes()),'lowSHA':H(lo.tobytes()),'decodedSHA':H(v.tobytes()),'evalSHA':H(Z.tobytes()),'originalOwnerHighExact':True,'trueOwnerCount':int(sel.sum()),'zeroFineOldPositionExact':tag=='zero','seconds':time.time()-t,'releaseReady':False};(O/f'{m}-split.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
