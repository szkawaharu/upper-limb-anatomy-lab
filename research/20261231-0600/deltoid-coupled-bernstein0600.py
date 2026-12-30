"""Numerical Bernstein surface bounds for a selected middle-deltoid relative screw chart.
For source scalar polynomial p(X), det = 1 + clip'(p) * grad(p) dot
original screw velocity. Bound both degree-d polynomials per ORIGINAL
source triangle with Bernstein coefficients and dyadic subdivision.
Long-double evaluation, explicit conservative numerical reserve, NOT
an exact interval arithmetic certificate nor tissue-interior proof."""
from pathlib import Path
from fractions import Fraction
import numpy as np,json,math,gzip,itertools,sympy
from scipy.spatial.transform import Rotation
import sys
O=Path('work0600/results');R=Path('/tmp/stock-trap0330/reference');S=.00555;tag=sys.argv[1];j=json.load(open(O/(tag+'.json')));selected=j['selected'];degree=int(j['degree']);terms=np.array(j['terms']);coef=np.array(selected['params'],np.longdouble);ctr=np.array(j['sourceCenterMm'],np.longdouble);scale=np.array(j['sourceScaleMm'],np.longdouble);keys=['v60DeltMid','v60DeltPost'];rig0=json.load(gzip.open('work0330/repo/research/20261231-0200/rig-stock0200-receipt.json.gz'))
multi=np.array([q for q in itertools.product(range(degree+1),repeat=3)if sum(q)==degree]);fact=math.factorial(degree);B=[]
for a in multi:
 row=[]
 for q in multi:
  z=Fraction(fact,math.prod(math.factorial(int(v))for v in q))
  for i in range(3):z*=Fraction(int(a[i]),degree)**int(q[i])
  row.append(sympy.Rational(z.numerator,z.denominator))
 B.append(row)
IV=sympy.Matrix(B).inv();I=np.array([[np.longdouble(str(IV[i,j].p))/np.longdouble(str(IV[i,j].q))for j in range(len(multi))]for i in range(len(multi))],np.longdouble);bary=multi.astype(np.longdouble)/degree;reserve=np.longdouble('0.000001')
def eval(Z,a):
 z=(Z-ctr)/scale;pp=np.stack([z**i for i in range(degree+1)],axis=2);A=np.ones((len(Z),len(terms)),np.longdouble)
 for j in range(3):A*=pp[:,j,terms[:,j]]
 raw=A@coef;G=np.zeros((len(Z),3),np.longdouble)
 for j in range(3):
  B=np.ones_like(A)
  for l in range(3):B*=pp[:,l,np.maximum(terms[:,l]-(l==j),0)]
  G[:,j]=(B@(coef*terms[:,j]))/scale[j]
 b=next(q['bones']for q in rig0['stockFrames']if q['angle']==a and q['yaw']==315);aa=b['scapula'];bb=b['humerus'];RA=Rotation.from_quat(aa['q']);RB=Rotation.from_quat(bb['q']);ta=np.array(aa['p'])/S-RA.apply(np.array(aa['rest'])/S);tb=np.array(bb['p'])/S-RB.apply(np.array(bb['rest'])/S);qr=RA.inv()*RB;tr=RA.inv().apply(tb-ta);r0=np.array(ctr,float);d=qr.apply(r0)+tr-r0;om=qr.as_rotvec();th=np.linalg.norm(om);K=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);K2=K@K;V=np.eye(3)+(1-np.cos(th))/th**2*K+(th-np.sin(th))/th**3*K2;u=np.cross(om.astype(np.longdouble),Z-r0.astype(np.longdouble))+np.linalg.solve(V,d).astype(np.longdouble);return raw,np.sum(G*u,axis=1)
def facmax(lo,hi):
 eps=np.longdouble('.015');out=np.zeros(len(lo),np.longdouble);mid=(lo<=1-eps)&(hi>=eps);out[mid]=1
 for lower,upper in [(lo,hi),(1-hi,1-lo)]:
  ix=(lower<eps)&(upper>0);a=np.clip(lower/eps,0,1);b=np.clip(upper/eps,0,1);t=np.clip(np.longdouble('.6'),a,b);f=18*t*t-32*t**3+15*t**4;out[ix]=np.maximum(out[ix],f[ix])
 return out
def actualfac(raw):
 e=np.longdouble('.015');d=((raw>0)&(raw<1)).astype(np.longdouble)
 for a in (raw,1-raw):
  m=(a>0)&(a<e);u=a[m]/e;d[m]=18*u*u-32*u**3+15*u**4
 return d
def bound(T,a):
 q=np.einsum('bk,nkj->nbj',bary,T);raw,dr=eval(q.reshape(-1,3),a);raw=raw.reshape(len(T),-1);dr=dr.reshape(len(T),-1);rc=raw@I.T;dc=dr@I.T;lo=rc.min(1)-reserve;hi=rc.max(1)+reserve;dlo=dc.min(1)-reserve;dhi=dc.max(1)+reserve;fm=facmax(lo,hi)+reserve;lower=1+np.minimum(dlo,0)*fm-reserve;upper=1+np.maximum(dhi,0)*fm+reserve;sample=1+actualfac(raw)*dr
 return lower,upper,sample.min(1),sample.max(1)
def split(T):
 a,b,c=T[:,0],T[:,1],T[:,2];ab=(a+b)/2;bc=(b+c)/2;ca=(c+a)/2
 return np.concatenate([np.stack([a,ab,ca],axis=1),np.stack([ab,b,bc],axis=1),np.stack([ca,bc,c],axis=1),np.stack([ab,bc,ca],axis=1)])
rows=[]
for angle in (30,60,90,135,171):
 for k in keys:
  X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(np.longdouble)/np.longdouble(str(S));F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);T=X[F];ids=np.arange(len(F));proved=0;failed=set();pendingParents=set();globalLo=np.longdouble('inf');globalHi=-np.longdouble('inf');history=[]
  for depth in range(6):
   if not len(T):break
   low=[];high=[];smin=[];smax=[]
   for i in range(0,len(T),1500):
    a,b,c,d=bound(T[i:i+1500],angle);low.append(a);high.append(b);smin.append(c);smax.append(d)
   lo=np.concatenate(low);hi=np.concatenate(high);sm=np.concatenate(smin);sx=np.concatenate(smax);good=(lo>=.5)&(hi<=2);actualBad=(sm<.5)|(sx>2);failed.update(map(int,ids[actualBad]));keep=~good&~actualBad
   if good.any():globalLo=min(globalLo,lo[good].min());globalHi=max(globalHi,hi[good].max())
   history.append({'depth':depth,'cells':len(T),'boundedCells':int(good.sum()),'sampleBadCells':int(actualBad.sum()),'unresolvedCells':int(keep.sum()),'unresolvedParentCount':int(len(np.unique(ids[keep])))})
   if depth==5:pendingParents=set(map(int,ids[keep]));break
   T=split(T[keep]);ids=np.tile(ids[keep],4)
  bad=failed|pendingParents;row={'angle':angle,'muscle':k,'originalFaces':len(F),'boundedOriginalFaces':len(F)-len(bad),'sampleViolationParentIDs':sorted(failed),'unresolvedParentIDs':sorted(pendingParents),'lowerBoundProvenCells':float(globalLo),'upperBoundProvenCells':float(globalHi),'history':history};rows.append(row);print(angle,k,len(F)-len(bad),'/',len(F),'violation',len(failed),'uncertain',len(pendingParents),flush=True)
  (O/(tag+'-coupled-surface0600.json')).write_text(json.dumps({'scope':__doc__,'selected':tag,'degree':degree,'reserve':float(reserve),'rows':rows,'releaseReady':False},indent=2))
