"""Exact-source common-map Float32 encoding diagnostic. Select nearby
representable coordinates by integer programming to preserve exact
separating axes and original-parent point contacts. Never
move an owner or split identical exact source coordinates. Source and
certified mathematical map are unchanged; candidate buffers require
independent full contact, shape, bone and display checks."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,time
from fractions import Fraction as Q
from functools import lru_cache
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import coo_matrix
D=Path('../../work1230/results');B=Path(sys.argv[2]);P=Path('/tmp/native-lat-field0200');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
mode=sys.argv[1];gridpath=Path(sys.argv[3]);witness=Path(sys.argv[4]);tag=sys.argv[5];radius=int(sys.argv[6])
r=json.load(open(B/'common-source-partition1200.json'));c=np.load(B/'compact-common-partition1200.npz');F=c['faces'];parent=c['parent'];used=c['used'];n=r['sourceVertices'];V0=np.fromfile(B/f'compact-common-{mode}1200.f32','<f4').reshape(-1,3);sourceF32=c['source']
m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X0=rd('sourceFloat32');F0=rd('faces');pins=rd('sourceIndex')[rd('pins')];pinset=set(map(int,pins));assert H(X0.tobytes())==r['sourceSHA']
new=json.loads(gzip.decompress((B/'common-source-partition1200-exact.json.gz').read_bytes()))
g=np.load(gridpath);W=g['mapped'];lo=tuple(Q.from_float(float(x))for x in g['origin']);h=Q.from_float(float(g['step']));nn=tuple(g['sourceShape']);hi=tuple(lo[k]+h*(nn[k]-1)for k in range(3))
s=(Path('research')/'pec_three_exact_contact1230.py').read_text();s=s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U');exec(compile(s,'exact rational helper','exec'))
@lru_cache(None)
def src(i):
 j=int(used[i]);return tuple(Q.from_float(float(x))for x in X0[j])if j<n else tuple(Q(x)*S for x in new[j-n])
@lru_cache(None)
def node(k):return tuple(Q.from_float(float(x))for x in W[k])
@lru_cache(None)
def mapped(i):
 x=tuple(v/S for v in src(i))
 if any(x[j]<lo[j]or x[j]>hi[j]for j in range(3)):return src(i)
 k=tuple(min(int(nn[j])-2,int((x[j]-lo[j])//h))for j in range(3));u=[(x[j]-lo[j]-h*k[j])/h for j in range(3)];o=sorted(range(3),key=lambda j:-u[j]);v=[u[j]for j in o];w=[1-v[0],v[0]-v[1],v[1]-v[2],v[2]];assert all(z>=0 for z in w)and sum(w)==1
 p0=list(k);p1=p0.copy();p1[o[0]]+=1;p2=p1.copy();p2[o[1]]+=1;p3=[k[j]+1 for j in range(3)];N=[node(tuple(p))for p in [p0,p1,p2,p3]]
 return tuple(sum(w[i]*N[i][j]for i in range(4))*S for j in range(3))
def sep(A,B):
 ea=[sub(A[(i+1)%3],A[i])for i in range(3)];eb=[sub(B[(i+1)%3],B[i])for i in range(3)];na=cross(ea[0],ea[1]);nb=cross(eb[0],eb[1]);axes=[na,nb]+[cross(a,b)for a in ea for b in eb]+[cross(na,a)for a in ea]+[cross(nb,b)for b in eb];out=[]
 for v in axes:
  if not any(v):continue
  aa=[dot(p,v)for p in A];bb=[dot(p,v)for p in B];gap=min(bb)-max(aa)
  if gap<=0:gap=min(aa)-max(bb);v=tuple(-x for x in v)
  if gap>0:out.append((float(gap)/(float(norm2(v))**.5),v,gap))
 return max(out,key=lambda a:a[0])if out else None
def weakaxes(A,B):
 ea=[sub(A[(i+1)%3],A[i])for i in range(3)];eb=[sub(B[(i+1)%3],B[i])for i in range(3)];na=cross(ea[0],ea[1]);nb=cross(eb[0],eb[1]);axes=[na,nb]+[cross(a,b)for a in ea for b in eb]+[cross(na,a)for a in ea]+[cross(nb,b)for b in eb];out={ }
 for v in axes:
  if not any(v):continue
  aa=[dot(p,v)for p in A];bb=[dot(p,v)for p in B];gap=min(bb)-max(aa)
  if gap<0:gap=min(aa)-max(bb);v=tuple(-x for x in v);aa=[-x for x in aa];bb=[-x for x in bb]
  if gap>=0:
   k=max(range(3),key=lambda i:abs(v[i]));key=tuple(x/abs(v[k])for x in v);zero=sum(bb[j]==aa[i] and A[i]!=B[j]for i in range(3)for j in range(3));shared=sum(bb[j]==aa[i] and A[i]==B[j]for i in range(3)for j in range(3));norm=float(norm2(v))**.5;pos=[float(b-a)/norm for a in aa for b in bb if b>a];single=(sum(x==max(aa)for x in aa)==1 or sum(x==min(bb)for x in bb)==1)
   out[key]=(single,-zero,shared,min(pos,default=0.),v,gap)
 q=sorted(out.values(),key=lambda z:z[:4],reverse=True);single=[z for z in q if z[0]];q=single or q
 return [(z[4],z[5])for z in q[:6]]
# Parent-separated and all source-child-separated exact actual hits.
z=json.loads(gzip.decompress(witness.read_bytes()));pairs={tuple(x['child'])for x in z['newOrIncreased']if x['sourceChild']=='separated' or (x['sourceParent']=='point'and x['actual']in ('segment','area'))};parentPoint={tuple(x['child'])for x in z['newOrIncreased']if x['sourceParent']=='point' and x['actual']in ('segment','area')}
# Optional accumulated constraints from previous independent audit.
if len(sys.argv)>7:
 old=json.load(open(sys.argv[7]));pairs|={tuple(x)for x in old['pairs']}
assert pairs
ids=sorted({int(v)for i,j in pairs for f in (F[i],F[j])for v in f})
groupBy={};groups=[];locked=[]
for i in ids:
 if i in groupBy:continue
 # prefilter using stored source Float32; canonicalize only truly
 # identical rational source coordinates, not merely rounded neighbors.
 si=src(i);near=np.flatnonzero(np.all(sourceF32==sourceF32[i],axis=1))
 members=[int(j)for j in near if src(int(j))==si];assert i in members
 gi=len(groups);groups.append(members);locked.append(any(j<n and j in pinset for j in members))
 for j in members:assert j not in groupBy;groupBy[j]=gi
 assert np.all(V0[members]==V0[i])
print('pairs',len(pairs),'affected input vertices',len(ids),'groups',len(groups),'locked',sum(locked),flush=True)
# Binary scalar choices. All entries represent actual Float32 values.
choices={};cols={};cost=[];lb=[];ub=[];ri=[];ci=[];va=[];row=0
def addrow(coeff,lower,upper):
 global row
 for j,v in coeff.items():
  if v!=0:ri.append(row);ci.append(j);va.append(v)
 lb.append(lower);ub.append(upper);row+=1
for gi,members in enumerate(groups):
 for k in range(3):
  x=V0[members[0],k];vals=[x]
  if not locked[gi]:
   a=b=x
   for j in range(radius):
    a=np.nextafter(a,np.float32(-np.inf));b=np.nextafter(b,np.float32(np.inf))
    if np.isfinite(a)and a!=x:vals.append(a)
    if np.isfinite(b)and b!=x:vals.append(b)
  vals=list(dict.fromkeys(vals));opts=np.array(vals,dtype='<f4');deltas=opts.astype(float)-float(x);choices[(gi,k)]=opts;idx=[]
  for o,d in zip(opts,deltas):
   idx.append(len(cost));cost.append(0. if d==0 else 1.+.01*abs(d)/max(np.max(abs(deltas)),1e-30))
  cols[(gi,k)]=idx;addrow({i:1. for i in idx},1.,1.)
witnesses=[]
for i,j in sorted(pairs):
 A=[mapped(int(v))for v in F[i]];Bq=[mapped(int(v))for v in F[j]];point=(i,j)in parentPoint
 if point:
  options=weakaxes(A,Bq);assert options,(i,j,classifyQ(A,Bq)[0])
 else:
  q=sep(A,Bq);assert q is not None,(i,j,classifyQ(A,Bq)[0]);gap,axis,gexact=q;options=[(axis,gexact)]
 indicators=[]
 if len(options)>1:
  for _ in options:indicators.append(len(cost));cost.append(0.)
  addrow({k:1. for k in indicators},1.,1.)
 for oi,(axis,gexact) in enumerate(options):
  norm=float(norm2(axis))**.5;gap=float(gexact)/norm;margin=1e-10 if point else min(gap*.25,1e-9);u=np.array([float(x)/norm for x in axis]);scale=1e8
  for a in map(int,F[i]):
   for b in map(int,F[j]):
    coef={};baseGap=float(np.dot(u,V0[b].astype(float)-V0[a].astype(float)))
    for vid,sgn in [(a,-1.),(b,1.)]:
     gi=groupBy[vid]
     for k in range(3):
      opts=choices[(gi,k)].astype(float)-float(V0[vid,k]);idx=cols[(gi,k)]
      for c0,v in zip(idx,opts):coef[c0]=coef.get(c0,0.)+sgn*u[k]*v*scale
    exactProjectedGap=dot(sub(mapped(b),mapped(a)),axis);assert exactProjectedGap>=0
    localmargin=0. if point and exactProjectedGap==0 else min(margin,float(exactProjectedGap)/norm*.25)if point else margin
    lower=(localmargin-baseGap)*scale
    if indicators:
     big=max(1.,lower-sum(min(0.,v)for v in coef.values())+1.);coef[indicators[oi]]=-big;lower-=big
    addrow(coef,lower,np.inf)
 witnesses.append({'child':[i,j],'exactGapMm':gap/float(S),'parentPoint':point,'axisOptions':len(options)})
mat=coo_matrix((va,(ri,ci)),shape=(row,len(cost))).tocsr()
from scipy.sparse.csgraph import connected_components
from types import SimpleNamespace
# Independent constraint components; a single infeasible point-contact
# neighborhood must not obscure other feasible local encoding repairs.
# If a component fails, preserve the already verified separated-contact
# encoding for that component; do not claim the point constraints passed.
base=np.fromfile(D/f'protected-rounded-{mode}.f32','<f4').reshape(-1,3);assert base.shape==V0.shape
fallback=np.zeros(len(cost))
for gi,members in enumerate(groups):
 for k in range(3):
  opts=choices[(gi,k)];match=np.flatnonzero(opts==base[members[0],k]);assert len(match);fallback[cols[(gi,k)][int(match[0])]]=1
graph=mat.copy();graph.data=np.ones_like(graph.data);G=graph.T@graph;G.data=np.ones_like(G.data);nc,lab=connected_components(G,directed=False);rx=mat.indptr;cx=mat.indices;rl=np.full(mat.shape[0],-1,int)
for j in range(mat.shape[0]):
 if rx[j+1]>rx[j]:
  k=lab[cx[rx[j]]];assert (lab[cx[rx[j]:rx[j+1]]]==k).all();rl[j]=k
 else:assert lb[j]<=0<=ub[j]
solution=fallback.copy();comp=[];t0=time.time()
for k in range(nc):
 cc=np.flatnonzero(lab==k);rr=np.flatnonzero(rl==k);q=mat[rr][:,cc]
 if not len(rr):continue
 if time.time()-t0>75:comp.append({'component':k,'variables':len(cc),'rows':len(rr),'status':'time cap'});continue
 z=milp(np.array(cost)[cc],integrality=np.ones(len(cc)),bounds=Bounds(0,1),constraints=LinearConstraint(q,np.array(lb)[rr],np.array(ub)[rr]),options={'time_limit':5,'mip_rel_gap':0.0001})
 if z.x is not None:solution[cc]=z.x
 comp.append({'component':k,'variables':len(cc),'rows':len(rr),'status':int(z.status),'hasSolution':z.x is not None})
res=SimpleNamespace(status=0 if all(x.get('hasSolution',False)for x in comp)else 2,message='Independent components, fallback preserved for infeasible components',x=solution)
print('components',len(comp),'feasible',sum(x.get('hasSolution',False)for x in comp),flush=True)
out={'scope':__doc__,'mode':mode,'tag':tag,'gridSHA':H(W.tobytes()),'priorSHA':H(V0.tobytes()),'radiusInFloat32Steps':radius,'pairs':[list(x)for x in sorted(pairs)],'components':comp,'parentPointPairs':len(parentPoint),'groups':len(groups),'lockedGroups':sum(locked),'variables':len(cost),'inequalities':row,'solverStatus':int(res.status),'message':str(res.message),'witnesses':witnesses,'releaseReady':False}
if res.x is None:
 (D/(tag+'-rounding.json')).write_text(json.dumps(out,indent=2));print(out,flush=True);exit(2)
V=V0.copy()
for gi,members in enumerate(groups):
 for k in range(3):
  opts=choices[(gi,k)];q=opts[np.argmax(res.x[cols[(gi,k)]])]
  if q!=V0[members[0],k]:V[members,k]=q
assert np.array_equal(V[pins],V0[pins])
@lru_cache(None)
def act(i):return tuple(Q.from_float(float(x))for x in V[i])
bad=[]
for i,j in sorted(pairs):
 ty,_=classifyQ([act(int(x))for x in F[i]],[act(int(x))for x in F[j]])
 if ty not in (('separated','point')if (i,j)in parentPoint else ('separated',)):bad.append([i,j,ty])
changed=np.flatnonzero(np.any(V.view('<u4')!=V0.view('<u4'),axis=1));delta=np.linalg.norm(V.astype(float)-V0.astype(float),axis=1)/float(S)
out.update({'changedVertices':len(changed),'changedIndices':changed.tolist(),'maxEncodingChangeMm':float(delta.max()),'exactTargetPairsNotSeparated':bad,'candidateSHA':H(V.tobytes())})
(D/(tag+'.f32')).write_bytes(V.tobytes());(D/(tag+'-rounding.json')).write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k not in ['pairs','changedIndices','witnesses']},flush=True)
