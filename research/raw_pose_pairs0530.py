"""Static same-topology exact relative surface-pair test for raw lift, native point,
and bone-linear+contact on actual p53. All affected faces vs neighbors; no continuous proof."""
from pathlib import Path as P
import json,hashlib,struct,subprocess,numpy as np,vtk,sys,base64
W=P('recovery1229-0530');D=P('recovery1229-0430/p53');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
mod=P('user-review-1222/2230/original-guards');sys.path.insert(0,str(mod));from linear_shared_feature import certify_shared
ns={};pr=mod/'linear_swept_separation.py';exec(compile(pr.read_text().replace('from rtree.index import Index,Property',''),str(pr),'exec'),ns);cert=ns['certify_batch'];EPS=ns['EPS'];exe=P('recovery1530/work/cross_bvh')
src=P('recovery1227-2300/work/center_mutual2300.py').read_text();a=src.index('def pairs(');b=src.index('def report(',a);exec(compile(src[a:b],'verified exact pair broad phase','exec'))
R=json.load(open(D/'receipt.json'));C=json.load(open(W/'direct/receipt.json'));lift=P('recovery1229-0500/raw-lift')
ids=['v60DeltPost','v60PecAbd']
def row(p,id):return next(x for x in p['rows']if x['id']==id)
def read(r,k,d):
 a=r[k];b=(D/a['file']).read_bytes();assert H(b)==a['sha'];return np.frombuffer(b,d)
def details(a,b):
 x,u,n=a;y,v,m=b
 return {'baseIntersections':len(x),'candidateIntersections':len(y),'newIntersections':len(y-x),'removedIntersections':len(x-y),'baseUnresolved':len(u),'candidateUnresolved':len(v),'newUnresolved':len(v-u),'addedPairs':[list(z)for z in sorted(y-x)],'unresolvedNewPairs':[list(z)for z in sorted(v-u)],'baseAabb':n,'candidateAabb':m}
def shared_pairs(F):
 inc={}
 for i,f in enumerate(F):
  for x in f:inc.setdefault(int(x),[]).append(i)
 return np.array(sorted({tuple(sorted((i,j)))for v in inc for i in inc[v]for j in inc[v]if i!=j}),int)
def sh(V,F,pp):
 fa=F[pp[:,0]];fb=F[pp[:,1]];m=fa[:,:,None]==fb[:,None,:];ma=m.any(2);mb=m.any(1);cnt=ma.sum(1);out=[]
 for k in [1,2]:
  ok=cnt==k;p=pp[ok];aa=fa[ok];bb=fb[ok];s0=ma[ok];s1=mb[ok];S=aa[s0].reshape(-1,k);A=aa[~s0].reshape(-1,3-k);B=bb[~s1].reshape(-1,3-k);fail=set()
  for st in range(0,len(p),4096):
   f,_=certify_shared(V,V,S[st:st+4096],A[st:st+4096],B[st:st+4096],max_depth=0);fail.update(tuple(z)for z in p[st:st+4096][list(f.keys())])
  out.append((k,fail,len(p)))
 return out
allrows=[]
for e in [93,101]:
 p=next(x for x in R['source']if x['elev']==e);r=next(x for x in C['frames']if x['elev']==e);meshes={}
 for x in p['rows']:
  id=x['id']
  if id not in ids:meshes[id]={'F':read(x,'faces','<u4').reshape(-1,3).astype(int),'lift':read(x,'positions','<f4').reshape(-1,3).astype(float)/s}
  else:
   q=np.load(P('recovery1229-0500')/('link-candidates' if id=='v60DeltPost' else 'link-candidates-more')/f'{id}-link.npz');f=q['faces'].astype(int);y=np.fromfile(lift/f'{id}-{e}-lift.f32','<f4').reshape(-1,3).astype(float)/s;local=next(a for a in r['local']if a['id']==id);m={'F':f,'lift':y}
   for k in ['direct','linear']:
    b=(W/'direct'/f'{e}-{id}-{k}.f32').read_bytes();assert H(b)==local[k+'Sha'];m[k]=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/s
   meshes[id]=m
 for id in ids:
  m=meshes[id];F=m['F'];affected=np.arange(len(F));out=[];pp=shared_pairs(F);baseline=hits(m['lift'],F,m['lift'],F,True);bs=sh(m['lift'],F,pp)
  for k in ['direct','linear']:
   z=details(baseline,hits(m[k],F,m[k],F,True));z.update(id='self-nonadjacent',kind=k);out.append(z);print(e,id,k,'self',z['newIntersections'],z['newUnresolved'],z['candidateIntersections'],flush=True)
   cs=sh(m[k],F,pp)
   for (n,a,nn),(n2,b,_)in zip(bs,cs):
    z={'id':f'self-shared-{n}','kind':k,'pairs':nn,'baseUnresolved':len(a),'candidateUnresolved':len(b),'newUnresolved':len(b-a),'newUnresolvedPairs':[list(v)for v in sorted(b-a)]};out.append(z)
  for oid,nm in meshes.items():
   if oid==id:continue
   G=nm['F'];base=hits(m['lift'],F,nm['lift'],G)
   for k in ['direct','linear']:
    z=details(base,hits(m[k],F,nm.get(k,nm['lift']),G));z.update(id=oid,kind=k);out.append(z)
   print(e,id,oid,[(x['kind'],x['newIntersections'],x['newUnresolved'])for x in out[-2:]],flush=True)
  allrows.append({'elev':e,'id':id,'rows':out});(W/'raw-pose-pairs.json').write_text(json.dumps({'scope':__doc__,'rows':allrows,'complete':len(allrows)==4,'releaseReady':False},indent=2,default=lambda x:int(x)))
