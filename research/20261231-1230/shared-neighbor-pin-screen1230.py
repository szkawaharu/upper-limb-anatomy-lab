"""Necessary common-chart pin compatibility screen at measured 90°.
Preserve LAT declared true owner constraints and existing stock binding
endpoint proxies (0/1 only). Evaluate within current LAT H12/H8 ambient
boxes, not full source neighbor coverage. Numerical sparse least-squares
residual and exact source-tetra static-rank witness; no attachment claim or
permission to move pins, no clinical or release conclusion."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,sys,importlib.util,re
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsmr
from scipy.spatial.transform import Rotation
from fractions import Fraction as Q
from collections import defaultdict
P=Path('../grid1200');W=Path('../grid1230');R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest()
s=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(s);s.loader.exec_module(g)
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==90);sp={k:(a,b)for k,a,b in re.findall(r"\{id:'(v(?:58|59|60)\w+)',file:'[^']+',bytes:\d+,a:'([^']+)',b:'([^']+)'",Path('index.html').read_text())};S=Q(111,20000);rig=g.rigs[90]
def rt(x,k):
 if k=='trunk':return x.copy()
 r=rig[k];return Rotation.from_quat(r['q']).apply(x-np.asarray(r['rest'])/g.S)+np.asarray(r['p'])/g.S
def rd(path,rec,dtype,shape):
 b=(path/rec['name']).read_bytes();assert H(b)==rec['sha'];return np.frombuffer(b,dtype).reshape(shape)
def det(a,b,c):return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def exactkey(x,lo,h,n):
 u=[(Q(float(v))/S-Q(float(a)))/Q(h)for v,a in zip(x,lo)];cell=[min(n[i]-2,u[i]//1)for i in range(3)];q=[u[i]-cell[i]for i in range(3)]
 order=sorted(range(3),key=lambda k:-q[k]);a,b,c=[q[i]for i in order];w=[1-a,a-b,b-c,c]
 if min(w)<=0:return None
 return tuple(cell)+tuple(order)
rows=[]
for label in ['commonrefine-fixed-h12-p000-w2.5','commonrefine-slide-h12-p000-w2.5','commonmargin-fixed-h8-p001-r0.35-m0.005']:
 z=np.load(P/(label+'.npz'));lo,n,h=z['lo'],z['n'],float(z['step']);mode='slide'if 'slide' in label else 'fixed'
 sel=(g.owners!=1)if mode=='slide'else np.ones(len(g.owners),bool);ids=g.ids[sel];own=g.owners[sel];x=g.X[ids];dest=x.copy();o=np.array(['trunk','scapula','humerus'])[own]
 for k in ['scapula','humerus']:dest[o==k]=rt(x[o==k],k)
 src=[x];ys=[dest];types=[np.array(['LAT']*len(x))];keys=[g.X0[ids]];owners=[o];rid=[ids];stockRows=[]
 for rec in sr['source']:
  k=rec['id']
  if k not in ['v58RhomboidMajor','v58Serratus','v59TrapLower','v60DeltPost']:continue
  raw=rd(R/'reference',rec['files']['rest'],'<f4',(-1,3));xp=raw.astype(float)/g.S;w=rd(R/'reference',rec['files']['weights'],'<f4',(-1,));fix=(w==0)|(w==1);inside=np.all((xp>=lo)&(xp<=lo+(n-1)*h),axis=1);sel=fix&inside;ix=np.flatnonzero(sel);a=xp[ix];b=a.copy();oo=np.array(sp[k])[w[ix].astype(int)]
  for j in np.unique(oo):b[oo==j]=rt(a[oo==j],j)
  jj,ww=g.weights(a,lo,n,h);y=np.einsum('ij,ijk->ik',ww,z['field'][jj]);err=np.linalg.norm(y-b,axis=1);stockRows.append({'muscle':k,'allProxyPins':int(fix.sum()),'insideCurrentChart':len(ix),'outside':int((fix&~inside).sum()),'currentCommonFieldMismatchOver0.1Mm':int((err>.1).sum()),'maxMismatchMm':float(err.max(initial=0))})
  src.append(a);ys.append(b);types.append(np.array([k]*len(ix)));keys.append(raw[ix]);owners.append(oo);rid.append(ix)
 src=np.concatenate(src);Y=np.concatenate(ys);types=np.concatenate(types);keys=np.concatenate(keys);owners=np.concatenate(owners);rid=np.concatenate(rid);j,w=g.weights(src,lo,n,h);support=np.unique(j);A=coo_matrix((w.ravel(),(np.repeat(np.arange(len(w)),4),np.searchsorted(support,j).ravel())),shape=(len(w),len(support))).tocsr()
 sol=[];result=[]
 for k in range(3):
  a=lsmr(A,Y[:,k],atol=1e-12,btol=1e-12,maxiter=4000);result.append(A@a[0]-Y[:,k]);sol.append({'axis':k,'status':int(a[1]),'iterations':int(a[2]),'residualNorm':float(a[3]),'normalResidualNorm':float(a[4])})
 res=np.linalg.norm(np.stack(result,1),axis=1)
 # Exact static affine witness: four noncoplanar stock trunk-proxy source
 # points strictly inside same tetra force identity; a moved LAT declared
 # owner point in that tetra contradicts exactly. Source F32 dyadic coords.
 static=defaultdict(list);moving=defaultdict(list)
 for i in np.flatnonzero(np.min(w,axis=1)>1e-8):
  if (types[i]!='LAT' and owners[i]=='trunk') or (types[i]=='LAT' and owners[i]!='trunk'):
   key=exactkey(keys[i],lo,h,n)
   if key is not None:(static if owners[i]=='trunk' else moving)[key].append(i)
 witnesses=[]
 for key in sorted(set(static)&set(moving)):
  ss=static[key];X=src[ss]
  if len(ss)<4:continue
  # Choose farthest independent vectors with robust numerical pivot, then
  # verify nonzero determinant using exact source Float32 dyadics.
  x0=X[0];D=X-x0;i1=int(np.argmax(np.linalg.norm(D,axis=1)));v=D[i1];i2=int(np.argmax(np.linalg.norm(np.cross(D,v),axis=1)));u=np.cross(v,D[i2]);i3=int(np.argmax(np.abs(D@u)))
  pick=[ss[i]for i in [0,i1,i2,i3]]
  xx=[[Q(float(k))for k in keys[i]]for i in pick];v0=[tuple(x[k]-xx[0][k]for k in range(3))for x in xx[1:]]
  d0=det(*v0)
  if not d0:continue
  for i in moving[key]:
   move=float(np.linalg.norm(Y[i]-src[i]))
   if move>.01:witnesses.append({'tetra':list(key),'staticStockMuscles':[str(types[j])for j in pick],'staticStockSourceIds':[int(rid[j])for j in pick],'exactNonzeroRawWorldDeterminant':str(d0),'movingLATSourceIndex':int(rid[i]),'requiredMoveMm':move})
 rows.append({'label':label,'mode':mode,'stock':stockRows,'combinedRows':len(src),'supportNodes':len(support),'leastSquares':sol,'residualOver0.1Mm':int((res>.1).sum()),'maxResidualMm':float(res.max()),'maxLATResidualMm':float(res[types=='LAT'].max()),'exactStaticRankConflicts':len(witnesses),'witnesses':witnesses[:100],'releaseReady':False})
 print({k:v for k,v in rows[-1].items()if k!='witnesses'},flush=True)
(W/'shared-neighbor-pin-screen1230.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
