"""Research exact owner-adjusted interpolation: evaluate exact rational
blend of endpoint ambient base+patch fields on independently reconstructed
source charts. Actual sampled owner target overwrites only true rigid
group nodes. Output exact split positions; no continuous actual-stock claim.
"""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np,json,pickle,gzip,hashlib,math,sys,time
D=Path('work2100idealruntime');A=Path('work2000advance');B=A/'expanded-source';P=Path('/tmp/native-lat-field0200');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
m=sys.argv[1];x=float(sys.argv[2]);a=1.046875;b=1.0625;t=(Q.from_float(x)-Q.from_float(a))/(Q.from_float(b)-Q.from_float(a));assert 0<t<1;O=D/f'idealowner-pose-{x:.12g}';O.mkdir(exist_ok=True)
chartR=json.load(open(A/'independent-chart2000.json'));p=np.load(B/'compact-common-partition1200.npz');F=p['faces'];used=p['used'];r=json.load(open(B/'common-source-partition1200.json'));assert H(F.astype('<u4').tobytes())==chartR['facesSHA']and H(used.tobytes())==chartR['usedSHA']
def rd(k):
 M=json.load(open(P/'manifest.json'));q=M['files'][k];v=(P/q['file']).read_bytes();assert H(v)==q['sha256'];return np.frombuffer(v,q['dtype']).reshape(q['shape'])
orig=rd('sourceFloat32');raw=(B/'common-source-partition1200-exact.json.gz').read_bytes();assert H(raw)==r['exactCoordinatesGzipSHA'];extra=json.loads(gzip.decompress(raw));n0=len(orig);pins=rd('sourceIndex')[rd('pins')];owner=rd('owners')
def blob(n,s):
 b=(A/n).read_bytes();assert H(b)==s;return pickle.loads(b)
base=blob('independent-base-chart.pkl',chartR['baseSHA']);fine=blob('independent-fine-chart.pkl',chartR['fineSHA'])
g=np.load(f'work1300/results/low-grid-owner-{m}1300.npz');nodes=set(map(int,g['humerus']))|(set(map(int,g['scapula']))if m=='fixed'else set());assert not nodes&set(map(int,g['stationary'])) and not nodes&set(map(int,g['boundary']))
Hactual=np.load(f'work2100advance/bridge-field-{m}-{x:.12g}-main.npz');tag='minslack'if m=='fixed'else'bonefix';dA=Path('work2030advance');dB=Path('work2000advance');deltaA=Path('work2030a1_046875'if m=='fixed'else'work2030linearfix');deltaB=Path('work2000h106disj'if m=='fixed'else'work2000bonefix106')
def array(d,tag,a,k):
 f=d/(f'{tag}-fine-{m}-{a:.12g}.npz'if k=='fine'else f'{tag}-field-{m}-{a:.12g}-{k}.npz');return np.load(f)['displacement'if k=='fine'else'mapped'].reshape(-1,3)
def intgrid(W):
 r=[float(v).as_integer_ratio()for v in W.ravel()];den=max(q for p,q in r);assert all(den%q==0 for p,q in r);return [tuple(r[i+k][0]*(den//r[i+k][1])for k in range(3))for i in range(0,len(r),3)],den
gr=[];maxd2=Q(0)
for bi,k in enumerate(['main','local','fine']):
 aa,da=intgrid(array(dA,'bridge',a,k));bb,db=intgrid(array(dB,tag,b,k));assert len(aa)==len(bb)
 den=math.lcm(da,db)*t.denominator;u=(den//(da*t.denominator))*(t.denominator-t.numerator);v=(den//(db*t.denominator))*t.numerator
 mix=[tuple(u*x+v*y for x,y in zip(p,q))for p,q in zip(aa,bb)]
 if bi==0:
  hh,dh=intgrid(Hactual['mapped'].reshape(-1,3));assert len(hh)==len(mix);common=math.lcm(dh,den)
  for i in nodes:
   diff=[Q(hh[i][k],dh)-Q(mix[i][k],den)for k in range(3)];maxd2=max(maxd2,sum(v*v for v in diff))
  if common!=den:mix=[tuple(v*(common//den)for v in rr)for rr in mix]
  for i in nodes:mix[i]=tuple(v*(common//dh)for v in hh[i])
  den=common
 gr.append((mix,den))
def shifts(p):
 q=np.load(p/f'vertex-delta-{m}.npz');return {int(i):tuple(Q.from_float(float(v))for v in d)for i,d in zip(q['indices'],q['deltaMm'])if np.any(d!=0)}
d0=shifts(deltaA);d1=shifts(deltaB);zero=(Q(0),)*3;corr={i:tuple((1-t)*a+t*b for a,b in zip(d0.get(i,zero),d1.get(i,zero)))for i in set(d0)|set(d1)}
def ev(q):
 z,i,u,w=q;P,d=gr[z];return tuple(Q(sum(v*P[k][j]for k,v in zip(i,u)),w*d)for j in range(3))
@lru_cache(None)
def coord(j):
 q=base[j];f=fine[j]
 if q is None:
  assert f is None;k=int(used[j]);v=tuple(Q.from_float(float(v))/S for v in orig[k])if k<n0 else tuple(Q(v)for v in extra[k-n0])
 else:
  v=ev(q)
  if f is not None:v=tuple(a+b for a,b in zip(v,ev(f)))
 if j in corr:v=tuple(a+b for a,b in zip(v,corr[j]))
 return tuple(v*S for v in v)
# verified exact upper on the actual sampled owner's source-node correction
n=(maxd2.numerator*10**24+maxd2.denominator-1)//maxd2.denominator;root=math.isqrt(n);root+=root*root<n;maxd=Q(root,10**12);assert maxd*maxd>=maxd2
def produce():
 Z=np.array([tuple(float(v)for v in coord(j))for j in range(len(base))],dtype='<f8');hi=Z.astype('<f4');lo=(Z-hi.astype(float)).astype('<f4');V=hi.astype(float)+lo.astype(float);assert np.all(lo.astype(float)-(V-hi.astype(float))==0)
 sel=owner!=1 if m=='slide'else np.ones(len(pins),bool);assert np.array_equal(hi[pins[sel]],Hactual['position'][pins[sel]])
 for k,v in [('hi',hi),('lo',lo),('decoded',V),('f64eval',Z)]:v.tofile(O/f'{m}-{k}.bin')
 for f in B.iterdir():
  p0=O/f.name
  if not p0.exists():p0.symlink_to(f.resolve())
 # source PL owner correction increases ambient displacement Lipschitz by <= 2sqrt(3)*delta/h.
 M=json.load(open('work2100interp/material-composed-selected2100.json'));q=next(z for z in M['rows']if z['mode']==m and z['interval']==[a,b]);L=Q(q['ambientDisplacementLipschitzUpper']);slo=Q(q['composedSingularLower']);shi=Q(q['composedSingularUpper']);dl=Q(q['composedDetLower']);du=Q(q['composedDetUpper']);J=Q(7,2)*maxd/Q.from_float(float(Hactual['step']));z=J/slo;nl=dl*(1-z)**3;nu=du*(1+z)**3;passed=slo-J>=Q(1,2)and shi+J<=2 and nl>=Q(1,2)and nu<=2 and L+J<1
 out={'scope':__doc__,'mode':m,'angle':x,'fraction':str(t),'facesSHA':chartR['facesSHA'],'sourceSHA':chartR['sourceSHA'],'decodedSHA':H(V.tobytes()),'highSHA':H(hi.tobytes()),'lowSHA':H(lo.tobytes()),'evalSHA':H(Z.tobytes()),'vertices':len(V),'originalOwnerHighExact':True,'trueOwnerCount':int(sel.sum()),'maxActualOwnerCorrectionMm':str(maxd),'ownerCorrectionSourceJacobianUpper':str(J),'materialDetLower':str(nl),'materialDetUpper':str(nu),'materialSingularLower':str(slo-J),'materialSingularUpper':str(shi+J),'globalDisplacementLipschitzUpper':str(L+J),'materialPassed':passed,'releaseReady':False};(O/f'{m}-split.json').write_text(json.dumps(out,indent=2));print({k:out[k]for k in ['mode','angle','decodedSHA','maxActualOwnerCorrectionMm','materialPassed']},flush=True)
if __name__=='__main__' and (len(sys.argv)==3 or sys.argv[3]=='produce'):produce()
