"""Exact source SAT support for true separated and tangent contact targets.
Preserve all original pins and source data. Enforce both old separation and newly identified exact contact with material
bands with independent actual geometry and positive determinant checks.
No physical joint-angle acceptance or bone/whole-body certification."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from scipy.spatial import cKDTree
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from fractions import Fraction as Q
from collections import defaultdict
from determinant_guard0930 import determinant_coefficients,positive_segment
from fixed_neighbor_support1030 import near_pairs
R=P('research');O=P('test-results/v077-three-fixed-axis-lp1230');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
def folder(name):return next(x.parent for x in P('/tmp/'+name).rglob('receipt.json'))
A=folder('pecraw1130');EARLY_DIR=folder('early1200');names=['v60PecStern','v60PecAbd','v60PecClav'];raw={};mats={}
for k in names:
 q=np.load(A/k/'source-raw-and-lift.npz')
 if k=='v60PecAbd':t=np.load(A/k/'component0-exact-tets.npz');major=np.arange(len(q['positionsMm']))
 else:t=np.load(next(P('/tmp/'+('stern'if k=='v60PecStern'else'clav')+'-tets1130').rglob('quality-exact-tets.npz')));major=t['rawMajorIndices']
 W=t['nodesMm'];E=t['elements'].astype(int);I=t['boundaryIndices'].astype(int);V=q['positionsMm'].copy();pin=q['rawFixed0']|q['rawFixed1'];V[major]=W[I];assert np.array_equal(V[pin],q['positionsMm'][pin]);raw[k]={'V':V,'F':q['faces'].astype(int),'pin':pin,'p0':q['rawFixed0'],'p1':q['rawFixed1']}
 E0=np.stack([W[E[:,i]]-W[E[:,0]]for i in [1,2,3]],axis=2);mats[k]={'W':W,'E':E,'I':I,'major':major,'inv':np.linalg.inv(E0),'w':t['restVolume']}
off=np.cumsum([0]+[len(raw[k]['V'])for k in names]+[len(mats[k]['W'])for k in names])
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pairs','exec'));oldSat=sat;oldEnum=enumerate_pairs
ss=(R/'pec_shared_cone1100.py').read_text();exec(compile(ss[:ss.index('out={}')],'shared','exec'))
def axes_ext(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1])
 cross=np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3)
 # Extra axes certify coplanar in-plane separation without reducing tolerance.
 z=np.concatenate([na[:,None],nb[:,None],cross,np.cross(na[:,None],ea),np.cross(nb[:,None],eb),np.cross(na[:,None],eb),np.cross(nb[:,None],ea),np.broadcast_to(np.eye(3)[None],(len(A),3,3))],1);l=norm(z);z/=np.maximum(l[:,:,None],1e-30)
 va=np.einsum('nvi,nki->nkv',A,z);vb=np.einsum('nvi,nki->nkv',B,z);ga=va.min(2)-vb.max(2);gb=vb.min(2)-va.max(2);g=np.maximum(ga,gb);g[l<1e-10]=-np.inf;z*=np.where(ga>=gb,1.,-1.)[:,:,None];return g,z
def sat(A,B):
 g,z=axes_ext(A,B);i=g.argmax(1);j=np.arange(len(A));return g[j,i],z[j,i]
def pair(a,b,X,Y,enhanced=True):
 global sat
 cur=sat
 if not enhanced:sat=oldSat
 try:return oldEnum(X[raw[a]['F']],Y[raw[b]['F']],raw[a]['F']if a==b else None,raw[b]['F']if a==b else None,a==b)
 finally:sat=cur
# Exact rational classification of stored Float64 near-coplanar shared-feature
# uncertainties. No numerical margin is lowered for nonadjacent pairs.
def rational_shared(V,F,i,j):
 A=F[i];B=F[j];s=np.intersect1d(A,B);o=s[0]
 def v(i):return tuple(Q.from_float(float(x))for x in V[i]-V[o]) # difference of stored floats below recomputed exactly
 def vec(i):return tuple(Q.from_float(float(x))-Q.from_float(float(y))for x,y in zip(V[i],V[o]))
 def cr(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
 def dot(a,b):return sum(x*y for x,y in zip(a,b))
 def zero(a):return not any(a)
 if len(s)==2:
  e=vec(s[1]);u=vec(np.setdiff1d(A,s)[0]);w=vec(np.setdiff1d(B,s)[0]);a=cr(e,u);b=cr(e,w)
  if zero(a)or zero(b):return None
  return zero(cr(a,b)) and dot(a,b)>0
 if len(s)!=1:return None
 u,v=map(vec,np.setdiff1d(A,s));p,q=map(vec,np.setdiff1d(B,s));n=cr(u,v);m=cr(p,q)
 if zero(n)or zero(m):return None
 d=cr(n,m)
 def inside(x,a,b,n):return dot(cr(x,b),n)>=0 and dot(cr(a,x),n)>=0
 if zero(d):return inside(u,p,q,m)or inside(v,p,q,m)or inside(p,u,v,n)or inside(q,u,v,n)
 for x in [d,tuple(-u for u in d)]:
  if inside(x,u,v,n)and inside(x,p,q,m):return True
 return False
def shared(V,F):
 a=audit(V,F);h={(z['shared'],*x)for z in a for x in z.get('hits',[])};u={(z['shared'],*x)for z in a for x in z.get('uncertain',[])};resolved=[]
 for z in sorted(u):
  k,i,j=z;x=rational_shared(V,F,i,j)
  if x is not None:resolved.append((z,bool(x)))
 for z,x in resolved:
  u.remove(z)
  if x:h.add(z)
 return h,u,len(resolved)
spec=[(a,b)for i,a in enumerate(names)for b in names[i:]]
rest={k:z['V']for k,z in raw.items()};base={k:pair(*k,rest[k[0]],rest[k[1]])for k in spec};baseOld={k:pair(*k,rest[k[0]],rest[k[1]],False)for k in spec};sh0={k:shared(raw[k]['V'],raw[k]['F'])for k in names}
# Exact saved diagnostic candidate from shared numerical field, no physical initial state.
def readpose(a):
 f=EARLY_DIR/f'diagnostic-a{a:g}.npz';q=np.load(f);assert np.array_equal(q['offset'],off)and float(q['a'])==a;v=q['coordinatesMm'];d={k:v[off[i]:off[i+1]]for i,k in enumerate(names)}
 for i,k in enumerate(names):m=mats[k];assert np.array_equal(v[off[i+3]:off[i+4]][m['I']],d[k][m['major']])
 return v,d
def inspect(d):
 rows=[];allsets={};sh=[]
 for a,b in spec:
  h,u,_=pair(a,b,d[a],d[b]);ho,uo,_=pair(a,b,d[a],d[b],False);h0,u0,_=base[a,b];oldh0,oldu0,_=baseOld[a,b]
  assert h<=ho, (a,b,len(h-ho))
  # An actual VTK hit may only be excluded by an additional strict separating
  # axis if the independent VTK predicate disagrees. Record it, never accept.
  actualDisagreement=len(ho-h);allsets[a,b]=(h,u)
  rows.append({'pair':[a,b],'source':len(h0),'newHits':len(h-h0),'newUncertain':len(u-u0),'oldNewHits':len(ho-oldh0),'oldNewUncertain':len(uo-oldu0),'disagreements':actualDisagreement,'newHitPairs':sorted(h-h0),'newUncertainPairs':sorted(u-u0)})
 for k in names:
  h,u,res=shared(d[k],raw[k]['F']);h0,u0,_=sh0[k];sh.append({'id':k,'newHits':len(h-h0),'newUncertain':len(u-u0),'rationalResolved':res})
 return rows,sh,allsets
# Exact candidate classification is independent of VTK labels.
z=(R/'pec_three_exact_contact1230.py').read_text()
exec(compile(z[z.index('def add('):z.index('def fixtures(')],'exact geometry','exec'))
def rational_axes(A,B):
 A=exact(A);B=exact(B);ea=[sub(A[(i+1)%3],A[i])for i in range(3)];eb=[sub(B[(i+1)%3],B[i])for i in range(3)];na=cross(ea[0],ea[1]);nb=cross(eb[0],eb[1]);axes=[na,nb]+[cross(x,y)for x in ea for y in eb]+[cross(n,x)for n in [na,nb]for x in ea+eb]+[(Q(1),Q(0),Q(0)),(Q(0),Q(1),Q(0)),(Q(0),Q(0),Q(1))]
 out=[]
 for ax in axes:
  if not any(ax):continue
  pa=[dot(x,ax)for x in A];pb=[dot(x,ax)for x in B]
  ga=min(pa)-max(pb);gb=min(pb)-max(pa)
  if max(ga,gb)<0:continue
  if gb>ga:ax=tuple(-u for u in ax);g=gb
  else:g=ga
  n=np.array([float(v)for v in ax]);l=norm(n);out.append((float(g)/l,n/l,g>0))
  if ga==gb:out.append((float(g)/l,-n/l,g>0))
 return out
def exact_status(d,details=False):
 res=[];target=[]
 for a,b in spec:
  h0,u0,_=baseOld[a,b];h,u,_=pair(a,b,d[a],d[b],False);C=Counter();maxLen=0.;rows=[]
  for i,j in sorted(h0|u0|h|u):
   fa=raw[a]['F'][i];fb=raw[b]['F'][j];p,x=classify(rest[a][fa],rest[b][fb]);q,y=classify(d[a][fa],d[b][fb])
   key=p+'->'+q;C[key]+=1
   if p=='separated' and q!='separated' or p=='point' and q in ('segment','area'):
    target.append(((a,b),(i,j),p,q));rows.append([i,j,p,q,float(y)**.5])
   elif p==q and q in ('segment','area') and y>x:
    C['enlargedExisting']+=1;maxLen=max(maxLen,float(y)**.5-float(x)**.5)
  res.append({'pair':[a,b],'counts':dict(C),'maxExistingLengthIncreaseMm':maxLen,'worseningContactDimension':len(rows),'targets':rows if details else []})
 return res,target
from collections import Counter
from scipy.spatial.transform import Rotation
G=folder('gap1230');fr=next(x for x in json.load(open(G/'receipt.json'))['frames']if x['pose']['tag']=='plane90');qH=fr['prep']['bones']['humerus'];R1=Rotation.from_quat(qH['q']);rv=R1.as_rotvec()
# Local joint correction from a single fixed numeric parameter only.
a=.000625;X,d=readpose(a);before,shBefore,setBefore=inspect(d);exactBefore,targets0=exact_status(d,True);targets=[(k,ij)for k,ij,p,q in targets0];targetStatus={(k,ij):p for k,ij,p,q in targets0};audits=[{'a':a,'priorExact':exactBefore}];print('TRUE_TARGET_BASELINE',json.dumps(exactBefore),flush=True)
print('TARGET_COUNT',len(targets),flush=True)
# When exact targets are small, solve in a canonical set where raw surfaces and
# tetra boundary nodes are represented by the same coordinates.
if len(targets)<=200 and targets:
 canon=[d[k].copy()for k in names];canonRest=[raw[k]['V']for k in names];pins=[raw[k]['pin']for k in names];nRaw=off[3];maps={};start=nRaw
 for i,k in enumerate(names):
  m=mats[k];W=X[off[i+3]:off[i+4]];inter=np.setdiff1d(np.arange(len(W)),m['I']);mp=np.empty(len(W),int);mp[m['I']]=off[i]+m['major'];mp[inter]=np.arange(start,start+len(inter));start+=len(inter);maps[k]=mp;canon.append(W[inter]);canonRest.append(m['W'][inter]);pins.append(np.zeros(len(inter),bool))
 Y=np.concatenate(canon);Y0=np.concatenate(canonRest);pin=np.concatenate(pins);Fglob={k:raw[k]['F']+off[i]for i,k in enumerate(names)};Tglob={k:maps[k][mats[k]['E']]for k in names}
 targetKey={(k,ij)for k,ij in targets}
 seed=set()
 for (a0,b0),(i,j) in targets:seed.update(Fglob[a0][i]);seed.update(Fglob[b0][j])
 # Add one ring to allow coherent local changes without moving original pins.
 ring=set(seed)
 for k,F in Fglob.items():ring.update(F[np.isin(F,list(seed)).any(1)].ravel().tolist())
 free=np.array(sorted(ring-set(np.flatnonzero(pin))),int);nd=3*len(free);var=np.full(len(Y),-1,int);var[free]=np.arange(len(free))
 def build(trust,mode):
  rr=[];cc=[];vv=[];bb=[];stats={'target':0,'unknownSource':0,'protected':0,'strict':0,'tangent':0,'fixedBlocked':0,'fixedBlockedPairs':[],'fixedAxisRotated':0}
  def row(ids,g,rhs):
   k=len(bb);bb.append(float(rhs))
   for i,n in enumerate(ids):
    if var[n]>=0:
     for z in range(3):rr.append(k);cc.append(3*var[n]+z);vv.append(float(g[i,z]))
  def sep(A,B,n,minGap):
   o=Y[A[0]];u=(Y[A]-o)@n;v=(Y[B]-o)@n
   for i in range(3):
    for j in range(3):row([A[i],B[j]],np.stack([-n,n]),u[i]-v[j]-minGap)
  margin=2*np.sqrt(3)*trust+.001
  for a0,b0 in spec:
   A=Fglob[a0];B=Fglob[b0];ia=np.flatnonzero(np.isin(A,free).any(1));ib=np.flatnonzero(np.isin(B,free).any(1));pairs=set()
   if len(ia):
    pairs|={(int(ia[i]),int(j))for i,j in near_pairs(Y[A[ia]],Y[B],sat,margin)}
   if len(ib):
    pairs|={(int(i),int(ib[j]))for i,j in near_pairs(Y[A],Y[B[ib]],sat,margin)}
   if a0==b0:pairs={tuple(sorted(x))for x in pairs if x[0]!=x[1] and not np.intersect1d(A[x[0]],B[x[1]]).size}
   # Targets are explicit even if support bounds are unusual.
   active={key for key in targetKey if mode=='all' or targetStatus[key]=='separated'}
   pairs|={ij for k,ij in active if k==(a0,b0)}
   for i,j in sorted(pairs):
    x=A[i];y=B[j];key=((a0,b0),(i,j));gap,n=sat(Y[x][None],Y[y][None])
    if key in active:
     opts=rational_axes(Y0[x],Y0[y]);p=targetStatus[key]
     if p=='separated':opts=[z for z in opts if z[2]]
     if not opts:stats['unknownSource']+=1;continue
     # The fixed insertion is rotated in this stored numerical stage.
     # A rest-space support need not be feasible in world-space. Include
     # the exact bone rotation at the saved parameter, and screen every
     # fixed-only row before the LP. Never move a pin to get feasibility.
     rot=Rotation.from_rotvec(rv*a);qopts=[(gap,n,strict,False)for gap,n,strict in opts]+[(gap,rot.apply(n),strict,True)for gap,n,strict in opts]
     o=Y[x[0]];fixedA=Y[x[pin[x]]]-o;fixedB=Y[y[pin[y]]]-o
     def fixed_margin(z):
      gap,n,strict,rotated=z;need=max(gap,1e-8) if strict else 0.
      fp=float((fixedA@n).min()-(fixedB@n).max()) if len(fixedA) and len(fixedB) else float('inf')
      return fp-need
     def score(z):
      gap,n,strict,rotated=z;return float(((Y[x]-o)@n).min()-((Y[y]-o)@n).max())
     feasible=[z for z in qopts if fixed_margin(z)>=-1e-10]
     if not feasible:
      stats['fixedBlocked']+=1;stats['fixedBlockedPairs'].append({'pair':[a0,b0],'faces':[i,j],'fixed':[len(fixedA),len(fixedB)],'bestFixedMarginMm':max(fixed_margin(z)for z in qopts),'status':p});continue
     gap,n,strict,rotated=max(feasible,key=score);sep(x,y,n,max(gap,1e-8) if strict else 0.);stats['target']+=1;stats['strict' if strict else 'tangent']+=1;stats['fixedAxisRotated']+=int(rotated)
    elif gap[0]>1e-7:
     sep(x,y,n[0],min(float(gap[0]),.0002));stats['protected']+=1
  # Exact original band limits, linearized only within trust box;
  # continue only after actual nonlinear geometry and material validation.
  def band(ids,g,val,lo,hi):
   row(ids,g,hi-val);row(ids,-g,val-lo)
  for k in names:
   F=Fglob[k];F=F[np.isin(F,free).any(1)];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
   for A in E:
    z=Y[A[1]]-Y[A[0]];val=norm(z);v0=norm(Y0[A[1]]-Y0[A[0]]);g=z/max(val,1e-30);band(A,np.stack([-g,g]),val,.5*v0,2*v0)
   for A in F:
    u=Y[A[1]]-Y[A[0]];v=Y[A[2]]-Y[A[0]];cr=np.cross(u,v);L=norm(cr);L0=norm(np.cross(Y0[A[1]]-Y0[A[0]],Y0[A[2]]-Y0[A[0]]));n=cr/max(L,1e-30);g1=.5*np.cross(v,n);g2=.5*np.cross(n,u);band(A,np.stack([-g1-g2,g1,g2]),L/2,.25*L0,L0)
   E=Tglob[k];ix=np.flatnonzero(np.isin(E,free).any(1));m=mats[k];inv=m['inv'][ix];T=E[ix];q=np.stack([Y[T[:,i]]-Y[T[:,0]]for i in (1,2,3)],axis=2)@inv
   J=np.linalg.det(q);B0=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);C=np.stack([np.cross(q[:,:,1],q[:,:,2]),np.cross(q[:,:,2],q[:,:,0]),np.cross(q[:,:,0],q[:,:,1])],axis=2);gg=np.einsum('tij,tkj->tki',C,B0)
   for ids,g,val in zip(T,gg,J):band(ids,g,val,.5,2.)
  # L1 objective for minimum non-arbitrary movement.
  for j in range(nd):
   for s in [1.,-1.]:
    rowid=len(bb);bb.append(0.);rr.extend([rowid,rowid]);cc.extend([j,j+nd]);vv.extend([s,-1.])
  A=coo_matrix((vv,(rr,cc)),shape=(len(bb),2*nd)).tocsr();return A,np.asarray(bb),stats
 trials=[];best=None
 for mode,trust in [('all',.012),('strict',.012),('all',.03),('strict',.03)]:
  A,b,stats=build(trust,mode);print('LP_SETUP',json.dumps({'trust':trust,'mode':mode,'free':len(free),'rows':A.shape[0],**stats}),flush=True)
  res=linprog(np.r_[np.zeros(nd),np.ones(nd)],A_ub=A,b_ub=b,bounds=[(-trust,trust)]*nd+[(0,trust)]*nd,method='highs',options={'time_limit':40,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
  if not res.success:
   print('LP_STATUS',mode,trust,res.status,res.message,flush=True);trials.append({'trust':trust,'mode':mode,'success':False,'status':int(res.status),'message':res.message,'stats':stats});continue
  Z=Y.copy();Z[free]+=res.x[:nd].reshape(-1,3);assert np.array_equal(Z[pin],Y[pin]);posed={k:Z[off[i]:off[i+1]]for i,k in enumerate(names)}
  rr,sh,_=inspect(posed);ex,exTargets=exact_status(posed,True);material=[]
  for k in names:
   m=mats[k];E=Tglob[k];F=Fglob[k];e=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);z=np.stack([Z[E[:,i]]-Z[E[:,0]]for i in (1,2,3)],axis=2)@m['inv'];J=np.linalg.det(z);o=np.stack([Y0[E[:,i]]-Y0[E[:,0]]for i in (1,2,3)],axis=2)@m['inv'];d=z-o;cert=positive_segment(determinant_coefficients(o,d),1.)
   ar=norm(np.cross(Z[F[:,1]]-Z[F[:,0]],Z[F[:,2]]-Z[F[:,0]]))/norm(np.cross(Y0[F[:,1]]-Y0[F[:,0]],Y0[F[:,2]]-Y0[F[:,0]]));er=norm(Z[e[:,1]]-Z[e[:,0]])/norm(Y0[e[:,1]]-Y0[e[:,0]])
   material.append({'id':k,'minJ':float(J.min()),'maxJ':float(J.max()),'bandOut':int(((J<.5)|(J>2)).sum()),'positiveSegmentFromRest':bool(cert),'areaBandOut':int(((ar<.5)|(ar>2)).sum()),'edgeBandOut':int(((er<.5)|(er>2)).sum())})
  ok=all(x['newHits']==0 and x['newUncertain']==0 and x['disagreements']==0 for x in rr)and all(x['newHits']==0 and x['newUncertain']==0 for x in sh)and all(x['bandOut']==0 and x['areaBandOut']==0 and x['edgeBandOut']==0 and x['positiveSegmentFromRest']for x in material)
  row0={'trust':trust,'mode':mode,'success':True,'stats':stats,'maxMovementMm':float(norm(Z-Y).max()),'pairs':rr,'shared':sh,'material':material,'strictRelativeStatic':bool(ok),'pinExact':True,'exactContact':ex,'exactTargetCount':len(exTargets)};trials.append(row0);print('EARLY_LP_RESULT',json.dumps({**row0,'pairs':[{k:v for k,v in x.items()if not k.endswith('Pairs')}for x in rr]}),flush=True)
  if len(exTargets)<len(targets) and all(x['bandOut']==0 and x['areaBandOut']==0 and x['edgeBandOut']==0 and x['positiveSegmentFromRest'] for x in material):
   f=O/'joint-early-static-candidate.npz';np.savez_compressed(f,coordinatesMm=Z,a=a,rawOffset=off[:4],**{k+'TetMap':maps[k]for k in names});best={'sha':H(f.read_bytes()),'a':a,'trust':trust,'exactTargetCount':len(exTargets),'mode':mode,'strictRelativeStatic':bool(ok)};break
 (O/'receipt.json').write_text(json.dumps({'audits':audits,'lpTrials':trials,'best':best,'releaseReady':False},indent=2))
else:
 (O/'receipt.json').write_text(json.dumps({'audits':audits,'targetCount':len(targets),'reason':'No local trial or too many targets','releaseReady':False},indent=2))
