"""Independent exact sample evaluation with separately rebuilt source
chart. No primary-chart or posed geometry reads. Evaluate exact rational
stored grid coefficients and compact correction; encode correctly-rounded
Float64 then high/low Float32 exact sum; verify true-owner high identity."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,pickle,hashlib,math,sys,time
D=Path('work2000advance');B=D/'expanded-source';G=Path(sys.argv[1]);tag=sys.argv[2];m=sys.argv[3];a=float(sys.argv[4]);deltaPath=Path(sys.argv[5]);O=Path(sys.argv[6]);O.mkdir(exist_ok=True,parents=True);P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000)
r=json.load(open(D/'independent-chart2000.json'));p=np.load(B/'compact-common-partition1200.npz');sourceR=json.load(open(B/'common-source-partition1200.json'));assert H(p['faces'].astype('<u4').tobytes())==r['facesSHA'] and H(p['used'].tobytes())==r['usedSHA'] and sourceR['sourceSHA']==r['sourceSHA'] and sourceR['exactCoordinatesDecodedSHA']==r['sourceExactSHA']
def blob(k,sha):
 b=(D/k).read_bytes();assert H(b)==r[sha];return b
base=pickle.loads(blob('independent-base-chart.pkl','baseSHA'));fine=pickle.loads(blob('independent-fine-chart.pkl','fineSHA'));Z=np.frombuffer(blob('independent-source-world.bin','outsideSHA'),'<f8').reshape(-1,3).copy();assert len(Z)==len(base)==len(fine)==r['vertices']
def intgrid(W):
 a=[float(v).as_integer_ratio()for v in W.ravel()];d=max(q for p,q in a);assert all(d%q==0 for p,q in a);return([tuple(a[i+j][0]*(d//a[i+j][1])for j in range(3))for i in range(0,len(a),3)],d)
g=[];hashes={}
for j,k in enumerate(['main','local','fine']):
 f=G/(f'{tag}-fine-{m}-{a:g}.npz'if k=='fine'else f'{tag}-field-{m}-{a:g}-{k}.npz');q=np.load(f);n=list(map(int,q['sourceShape']));origin=list(map(str,[Q.from_float(float(v))for v in q['origin']]));h=str(Q.from_float(float(q['step'])));assert r['gridDefinition'][j]=={'shape':n,'origin':origin,'step':h}
 W=q['displacement'if k=='fine'else'mapped'];g.append(intgrid(W));hashes['fineDisplacement'if k=='fine'else k]=H(W.tobytes())
 if k=='main':owner=q['position']
delta=np.load(deltaPath);corr={int(i):tuple(Q.from_float(float(v))for v in d)for i,d in zip(delta['indices'],delta['deltaMm'])if np.any(d!=0)}
def ev(s):
 t,ids,nums,d=s;points,den=g[t];return tuple(sum(w*points[i][k]for i,w in zip(ids,nums))for k in range(3)),d*den
t=time.time()
for j,q in enumerate(base):
 f=fine[j]
 if q is None:
  assert f is None and j not in corr;continue
 v,d=ev(q)
 if f is not None:
  w,e=ev(f);gcd=math.gcd(d,e);v=tuple(v[k]*(e//gcd)+w[k]*(d//gcd)for k in range(3));d*=e//gcd
 if j in corr:Z[j]=[float((Q(v[k],d)+corr[j][k])*S)for k in range(3)]
 else:Z[j]=[float(Q(v[k]*111,d*20000))for k in range(3)]
hi=Z.astype('<f4');lo=(Z-hi.astype(float)).astype('<f4');V=hi.astype(float)+lo.astype(float);assert np.all(abs(hi.astype(float))>=abs(lo.astype(float))) and np.all(lo.astype(float)-(V-hi.astype(float))==0)
M=json.load(open(P/'manifest.json'))
def rd(k):
 q=M['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');sel=owners!=1 if m=='slide' else np.ones(len(pins),bool);assert np.array_equal(hi[pins[sel]],owner[pins[sel]])
for k,v in [('hi',hi),('lo',lo),('decoded',V),('f64eval',Z)]:v.tofile(O/f'{m}-{k}.bin')
o={'scope':__doc__,'angle':a,'mode':m,'gridSHA':hashes,'sourceSHA':r['sourceSHA'],'facesSHA':r['facesSHA'],'vertices':len(V),'highSHA':H(hi.tobytes()),'lowSHA':H(lo.tobytes()),'decodedSHA':H(V.tobytes()),'evalSHA':H(Z.tobytes()),'exactDecodedBinary64':True,'originalOwnerHighExact':True,'trueOwnerCount':int(sel.sum()),'chartRebuiltIndependently':True,'seconds':time.time()-t,'releaseReady':False};(O/f'{m}-split.json').write_text(json.dumps(o,indent=2));print(o,flush=True)
