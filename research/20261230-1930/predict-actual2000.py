"""Incremental prediction using measured owner harmonic + accepted .75 free map.
No interpolation of actual bone transforms. Optionally transport actual
contact loci using measured stock triangle increments. Original source and
true owner positions fixed, existing fine-cell support locked."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,itertools
from scipy.sparse import coo_matrix
from scipy.optimize import lsq_linear
D=Path(sys.argv[1]);D.mkdir(exist_ok=True);a=float(sys.argv[2]);m=sys.argv[3];family=sys.argv[4];tang=float(sys.argv[5]);stockroot=Path(sys.argv[6]);A=Path('work1730adaptexact');B=Path('work1800');M=Path('work1800mid');P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();q=json.load(open(P/'manifest.json'));p=np.load(B/'expanded-source/compact-common-partition1200.npz');F=p['faces'];I=np.fromfile(B/'joint-indices.bin','<i4').reshape(-1,8);W=np.fromfile(B/'joint-weights.bin','<f8').reshape(-1,8);T=np.fromfile(B/'joint-blocks.bin','<i4').reshape(-1,8)
def rd(k):
 r=q['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');sel=owners!=1 if m=='slide'else np.ones(len(pins),bool);S=np.load(f'work1300/results/low-grid-owner-{m}1300.npz')
tag='minslack' if m=='fixed' else 'bonefix';oldf=[Path('work1930advance')/f'{tag}-field-{m}-0.9375-{k}.npz'for k in ['main','local']]+[Path('work1930advance')/f'{tag}-fine-{m}-0.9375.npz']
prevf=[Path('work1930advance')/f'{tag}-field-{m}-0.875-{k}.npz'for k in ['main','local']]+[Path('work1930advance')/f'{tag}-fine-{m}-0.875.npz']
old=[np.load(f)for f in oldf];prev=[np.load(f)for f in prevf];harm0=np.load(f'work1930advance/harmonic-{m}-0.9375.npz')['mapped'];harm1=np.load(f'work1930advance/harmonic-{m}-0.875.npz')['mapped'];hpath=D/f'harmonic-{m}-{a:g}.npz'
if not hpath.exists():hpath=B/f'harmonic-{m}-{a:g}.npz'
newharm=np.load(hpath);h=newharm['mapped'];keys=['mapped','mapped','displacement'];base=[]
ratio=(a-.9375)/.0625
for b,k in enumerate(keys):
 if b==0:
  v=h+(old[b][k]-harm0)
  if family=='extrap':v+=ratio*((old[b][k]-harm0)-(prev[b][k]-harm1))
 else:
  v=old[b][k].copy()
  if family=='extrap':v+=ratio*(old[b][k]-prev[b][k])
 base.append(v)
def save(tag,grids):
 for i,k in enumerate(['main','local','fine']):
  f=D/(f'{tag}-fine-{m}-{a:g}.npz'if k=='fine'else f'{tag}-field-{m}-{a:g}-{k}.npz');g=old[i];o={keys[i]:grids[i],'origin':g['origin'],'step':g['step'],'sourceShape':g['sourceShape']}
  if i==0:o['position']=newharm['position']
  np.savez_compressed(f,**o)
save(family,base)
if tang<0:sys.exit(0)
ref=json.load(gzip.open(f'work2000advance/actual-correspondence-{m}.json.gz'));assert ref['facesSHA']==H(F.tobytes());rows=ref['correspondences'];vs=np.unique(F[[z['child']for z in rows]]);free=[];locks=[];coords=[]
for b,k in enumerate(keys):
 g=old[b];n=g['sourceShape'];c=np.stack(np.unravel_index(np.arange(np.prod(n)),tuple(n)),1);coords.append(c);L=np.flatnonzero(((c==0)|(c==n-1)).any(1));ps=pins[sel];L=np.unique(np.r_[L,I[ps][(T[ps]==b)&(W[ps]>0)&(I[ps]>=0)]])
 if b==0:L=np.unique(np.r_[L,S['humerus'],S['scapula'],S['stationary']])
 if b==2:
  z=json.load(open('work1730adaptexact/strip-receipt1730.json'));o=np.array(z['oldOffset']);on=np.array(z['oldShape']);q0=np.rint((np.array(z['clipOrigin'])-g['origin'])/float(g['step'])).astype(int);qn=np.array(z['clipShape']);cells=np.zeros(tuple(n-1),bool);cells[o[0]:o[0]+on[0]-1,o[1]:o[1]+on[1]-1,o[2]:o[2]+on[2]-1]=True;cells[q0[0]:q0[0]+qn[0]-1,q0[1]:q0[1]+qn[1]-1,q0[2]:q0[2]+qn[2]-1]=True;ok=np.ones(len(c),bool)
  for dx in itertools.product([-1,0],repeat=3):
   cc=c+np.array(dx);valid=((cc>=0)&(cc<n-1)).all(1);j=np.flatnonzero(valid);ok[j]&=cells[tuple(cc[j].T)]
  L=np.unique(np.r_[L,np.flatnonzero(~ok)])
 locks.append(L);z=np.unique(I[vs][(T[vs]==b)&(W[vs]>0)&(I[vs]>=0)]);# support only (halo fixed)
 free.extend((b,int(i))for i in np.setdiff1d(z,L))
lookup={x:i for i,x in enumerate(free)};N=len(free)*3;assert N>0
# Predicted coordinates of only the contact vertices, using exact source
# stencil weights converted to F64; independent exact field audit follows.
Z=np.empty((len(F),0)) if False else np.zeros((len(I),3));baseflat=[v.reshape(-1,3)for v in base]
# All contact vertices lie within charts; for those with no chart source
# coordinates are unchanged. Read old exact endpoint decoded coords.
pa=Path('work1930hi9375/prism-pose-0.9375' if m=='fixed' else 'work1930bonefix9375/prism-pose-0.9375');actual=np.fromfile(pa/f'{m}-decoded.bin','<f8').reshape(-1,3)/.00555;Z[:]=actual
for j in vs:
 terms=[(int(t),int(i),w)for t,i,w in zip(T[j],I[j],W[j])if w>0 and i>=0]
 if terms:Z[j]=sum((baseflat[t][i]*w for t,i,w in terms),start=np.zeros(3))
# Actual stock triangle target at SAME fixed barycentric coordinate.
sr=json.load(open(stockroot/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==a);stock={}
def load(root,q,dt):
 v=(root/q['name']).read_bytes();assert H(v)==q['sha'];return np.frombuffer(v,dt).reshape(-1,3)
for q in sr['source']:
 k=q['id']
 if k in ['v58Serratus','v59TrapLower']:stock[k]=(load(stockroot,pose['files'][k],'<f4').astype(float)/.00555,load(stockroot/'reference',q['files']['faces'],'<u4'))
ii=[];jj=[];vv=[];rhs=[];weights=[];dataCount=0
def addrow(v,r):
 j=len(rhs)
 for k,x in v.items():
  if x:ii.append(j);jj.append(k);vv.append(x)
 rhs.append(float(r))
lockedPts=0
for p0 in rows:
 u=np.array(p0['nativeWeights']);v=np.array(p0['stockWeights']);f=F[p0['child']];Y,G=stock[p0['muscle']];g=G[p0['neighbor']];tgt=v@Y[g];src=u@Z[f];delta=tgt-src;co={}
 for j,x in enumerate(f):
  for t,i,w in zip(T[x],I[x],W[x]):
   y=lookup.get((int(t),int(i)))
   if y is not None and w:co[y]=co.get(y,0.)+u[j]*w
 if not co:lockedPts+=1;continue
 normal=np.cross(Y[g[1]]-Y[g[0]],Y[g[2]]-Y[g[0]]);nl=np.linalg.norm(normal)
 if not nl:continue
 normal/=nl;Q=tang*np.eye(3)+(1-tang)*np.outer(normal,normal)
 for j in range(3):addrow({3*i+k:w*Q[j,k]for i,w in co.items()for k in range(3)},Q[j]@delta)
dataCount=len(rhs);lam=.25;smooth=.6
for j,(b,i) in enumerate(free):
 for k in range(3):addrow({3*j+k:lam},0)
 n=old[b]['sourceShape'];c=coords[b][i]
 for ax in range(3):
  for sg in [-1,1]:
   u=c.copy();u[ax]+=sg
   if not(0<=u[ax]<n[ax]):continue
   i1=int(np.ravel_multi_index(u,tuple(n)));other=lookup.get((b,i1))
   if other is not None and sg<0:continue
   for k in range(3):
    co={3*j+k:smooth}
    if other is not None:co[3*other+k]=-smooth
    addrow(co,0)
A0=coo_matrix((vv,(ii,jj)),shape=(len(rhs),N)).tocsr();b=np.array(rhs);caps=np.repeat([.02 if t==2 else .035 for t,i in free],3);fit=lsq_linear(A0,b,bounds=(-caps,caps),tol=1e-7,lsmr_tol=1e-8,max_iter=120)
delta=fit.x.reshape(-1,3);out=[g.copy()for g in base];flat=[g.reshape(-1,3)for g in out]
for (t,i),v in zip(free,delta):flat[t][i]+=v
for t,L in enumerate(locks):assert np.array_equal(flat[t][L],baseflat[t][L])
name=f'{family}fit{int(tang*100):02d}';save(name,out)
z=A0[:dataCount]@fit.x-b[:dataCount];q={'scope':__doc__,'mode':m,'angle':a,'family':family,'tangentWeight':tang,'dataRows':dataCount,'correspondences':len(rows),'lockedCorrespondences':lockedPts,'freeNodes':len(free),'maxCorrectionMm':float(np.linalg.norm(delta,axis=1).max()),'initialRmsMm':float(np.sqrt(np.mean(b[:dataCount]**2))),'finalRmsMm':float(np.sqrt(np.mean(z*z))),'solverSuccess':bool(fit.success),'releaseReady':False};(D/f'{name}-{a:g}-{m}.json').write_text(json.dumps(q,indent=2));print(q,flush=True)
