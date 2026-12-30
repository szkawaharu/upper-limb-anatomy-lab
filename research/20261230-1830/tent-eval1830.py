"""Source-topology-preserving volumetric extension for vertical vertex-star repair.
On each incident triangle projected to xy, lambda is the center barycentric
hat and z0 its plane height. Continuous piecewise-affine correction
delta * max(0,lambda-|z-z0|/h) is zero outside its double-tetra support.
Exact rational clipping checks no nonincident source triangle enters any
support interior. Sum of corrections remains vertical; derivative bound
certifies global injection. This is a research certificate, not release."""
from pathlib import Path
import numpy as np,json,pickle,gzip,hashlib,sys,math
from fractions import Fraction as Q
from functools import lru_cache
D=Path('work1830vertex');G=Path('work1830fit');A=G/'disjunctive-pose-0.8125';B=G/'expanded-source';P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);m=sys.argv[1];h=Q(sys.argv[2]);p=np.load(B/'compact-common-partition1200.npz');F=p['faces'];used=p['used'];r=json.load(open(B/'common-source-partition1200.json'));n0=r['sourceVertices'];new=json.load(gzip.open(B/'common-source-partition1200-exact.json.gz'));M=json.load(open(P/'manifest.json'));rr=M['files']['sourceFloat32'];bb=(P/rr['file']).read_bytes();assert H(bb)==rr['sha256'];X=np.frombuffer(bb,rr['dtype']).reshape(rr['shape']);base=pickle.load(open(G/'base-chart.pkl','rb'));fine=pickle.load(open(G/'fine-chart.pkl','rb'));grids=[]
for k in ['main','local','fine']:
 q=np.load(G/(f'disjunctive-fine-{m}-0.8125.npz'if k=='fine'else f'disjunctive-field-{m}-0.8125-{k}.npz'));W=q['displacement'if k=='fine'else'mapped'];flat=W.reshape(-1,3);ra=[float(v).as_integer_ratio()for v in flat.ravel()];den=max(y for x,y in ra);assert all(den%y==0 for x,y in ra);grids.append(([tuple(ra[3*j+i][0]*(den//ra[3*j+i][1])for i in range(3))for j in range(len(flat))],den))
def rat(row):
 t,ids,w,wd=row;I,gd=grids[t];return tuple(Q(sum(w[k]*I[ids[k]][j]for k in range(4)),wd*gd)for j in range(3))
@lru_cache(None)
def coord(j):
 q=base[j]
 if q is None:
  assert fine[j] is None;k=int(used[j]);return tuple(Q.from_float(float(v))/S for v in X[k])if k<n0 else tuple(Q(v)for v in new[k-n0])
 b=rat(q);f=fine[j];return b if f is None else tuple(x+y for x,y in zip(b,rat(f)))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def area2(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def clip(poly,fn):
 if not poly:return []
 out=[]
 for i,x in enumerate(poly):
  y=poly[(i+1)%len(poly)];u,v=fn(x),fn(y)
  if u>=0:out.append(x)
  if u*v<0:out.append(tuple((v*a-u*b)/(v-u)for a,b in zip(x,y)))
 return list(dict.fromkeys(out))
def plane(A):
 a,b,c=A;den=area2(a,b,c);assert den
 def lam(x):
  return (area2(x,b,c)/den,area2(a,x,c)/den,area2(a,b,x)/den)
 def z0(x):return sum(w*p[2]for w,p in zip(lam(x),A))
 return lam,z0,den
def xyarea(poly):return sum(poly[i][0]*poly[(i+1)%len(poly)][1]-poly[i][1]*poly[(i+1)%len(poly)][0]for i in range(len(poly))) if len(poly)>=3 else Q(0)
V=np.fromfile(A/f'{m}-decoded.bin','<f8').reshape(-1,3)/.00555;T=V[F];lo=T.min(1);hi=T.max(1);delta=np.load(D/f'vertex-delta-{m}.npz');centers=[(int(i),Q.from_float(float(d[2])))for i,d in zip(delta['indices'],delta['deltaMm'])if np.any(d!=0)];assert all(d[0]==d[1]==0 for d in delta['deltaMm'])
rows=[];allHi=Q(0);maxD=Q(0);globalGrad=Q(0);bad=[]
for center,shift in centers:
 ids=np.flatnonzero(np.any(F==center,axis=1));star=set(map(int,ids));tri=[]
 # Rotate each face so center is first, keeping orientation.
 for i in ids:
  f=F[i];j=int(np.flatnonzero(f==center)[0]);f=np.roll(f,-j);a=[coord(int(k))for k in f];lam,z0,den=plane(a);tri.append((int(i),f,a,lam,z0,den))
 assert len(set(1 if x[-1]>0 else -1 for x in tri))==1
 # Verify no positive-area overlap between the projected fan triangles.
 for i in range(len(tri)):
  ai=tri[i][2]
  for j in range(i+1,len(tri)):
   bj=tri[j][2];lam=tri[i][3];cp=list(bj)
   for k in range(3):cp=clip(cp,lambda x,k=k:lam(x)[k])
   if xyarea(cp):bad.append({'center':center,'projectionOverlap':[tri[i][0],tri[j][0]]})
 maxGrad2=Q(0);ncheck=0;outside=[]
 for face,f,a,lam,z0,den in tri:
  # Derivative of lambda_c and z0 along x,y; correction on either
  # half tetra f=lambda_c ± (z-z0)/h.
  z=(Q(0),Q(0),Q(0));e=[(Q(1),Q(0),Q(0)),(Q(0),Q(1),Q(0))];dl=[lam(x)[0]-lam(z)[0]for x in e];dz=[z0(x)-z0(z)for x in e]
  for s in (-1,1):
   g=[shift*(dl[k]+s*dz[k]/h)for k in range(2)]+[-s*shift/h];maxGrad2=max(maxGrad2,sum(x*x for x in g))
  av=np.array([[float(x)for x in v]for v in a]);lb=av.min(0);ub=av.max(0);lb[2]-=float(h);ub[2]+=float(h);cand=np.flatnonzero(((hi>=lb-1e-8)&(lo<=ub+1e-8)).all(1))
  for j in cand:
   if int(j) in star:continue
   poly=[coord(int(x))for x in F[j]]
   for k in range(3):poly=clip(poly,lambda x,k=k:lam(x)[k])
   if not poly:continue
   # Intersect with sloped tent cap above and below.
   poly=clip(poly,lambda x:h*lam(x)[0]-(x[2]-z0(x)));poly=clip(poly,lambda x:h*lam(x)[0]+(x[2]-z0(x)))
   ncheck+=1
   if not poly:continue
   # The two cap values must both be strictly positive somewhere on clipped
   # polygon. Convexity makes the average witness valid.
   witness=tuple(sum(x[k]for x in poly)/len(poly)for k in range(3));value=lam(witness)[0]-abs(witness[2]-z0(witness))/h
   if value>0:outside.append({'face':int(j),'incident':face,'hatValue':float(value)})
 # Rational conservative bound sqrt(maxGrad2) by a 1e-6 upward dyadic
 # rational verified by squaring.
 u=Q(math.ceil(math.sqrt(float(maxGrad2))*1000000)+1,1000000);assert u*u>=maxGrad2;globalGrad+=u;maxD+=abs(shift)/h
 rows.append({'center':center,'shiftZMm':float(shift),'incidentFaces':len(tri),'testedClips':ncheck,'nonIncidentInteriorIntersections':outside,'gradFrobeniusUpper':float(u),'verticalDerivativeAbsUpper':float(abs(shift)/h)})
q={'scope':__doc__,'mode':m,'heightMm':float(h),'centers':rows,'projectionOverlapFailures':bad,'nonincidentIntersections':sum(len(x['nonIncidentInteriorIntersections'])for x in rows),'globalCorrectionGradientFrobeniusUpper':float(globalGrad),'globalVerticalDerivativeAbsUpper':float(maxD),'correctionDeterminantLower':float(1-maxD),'correctionDeterminantUpper':float(1+maxD),'correctionSingularLower':float(1-globalGrad),'correctionSingularUpper':float(1+globalGrad),'tentInjectionSufficient':maxD<1 and not bad,'releaseReady':False};(D/f'tent-{m}-{str(h).replace("/","_")}.json').write_text(json.dumps(q,indent=2));print(m,'h',h,'projection failures',len(bad),'nonincident interior',q['nonincidentIntersections'],'grad',float(globalGrad),'derivative',float(maxD),flush=True)

# Material-map-consistent ideal pose: only the three centers are affected;
# all other original source vertices retain their independently encoded
# base field. Recompute exact rational center coordinates, not decoded
# rounded base coordinates. Existing source topology unchanged.
assert q['tentInjectionSufficient'] and not q['nonincidentIntersections']
O=D/'tent-pose-0.8125';O.mkdir(exist_ok=True)
for f in B.iterdir():
 p=O/f.name
 if not p.exists():p.symlink_to(f.resolve())
Z=np.fromfile(A/f'{m}-f64eval.bin','<f8').reshape(-1,3).copy()
for i,delta in centers:
 x=coord(i);Z[i]=[float(v*S)for v in (x[0],x[1],x[2]+delta)]
hi=Z.astype('<f4');lo=(Z-hi.astype(float)).astype('<f4');dec=hi.astype(float)+lo.astype(float);mask=np.ones(len(Z),bool);mask[[i for i,d in centers]]=False
assert np.array_equal(dec[mask],np.fromfile(A/f'{m}-decoded.bin','<f8').reshape(-1,3)[mask]);assert np.all(lo.astype(float)-(dec-hi.astype(float))==0)
for k,v in [('hi',hi),('lo',lo),('decoded',dec),('f64eval',Z)]:v.tofile(O/f'{m}-{k}.bin')
b=json.load(open(A/f'{m}-split.json'));b.update({'scope':'Exact ideal base map composed with certified local vertical star tents, research-only','baseDecodedSHA':b['decodedSHA'],'highSHA':H(hi.tobytes()),'lowSHA':H(lo.tobytes()),'decodedSHA':H(dec.tobytes()),'evalSHA':H(Z.tobytes()),'correctionCentres':len(centers),'deltaSHA':H((D/f'vertex-delta-{m}.npz').read_bytes()),'tentGradientUpper':q['globalCorrectionGradientFrobeniusUpper'],'releaseReady':False});(O/f'{m}-split.json').write_text(json.dumps(b,indent=2));print('COMPOSED',m,b['decodedSHA'])
