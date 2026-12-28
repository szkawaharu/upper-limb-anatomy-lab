"""Independent exact static surface pair checks for p53 posterior deltoid
local scalar transport. Original source arrays, Float32 pins and faces fixed.
All changed faces vs every other 16 stock muscles and self/shared features.
Static relative diagnostic only; no continuous, clinical or release claim."""
from pathlib import Path as P
import numpy as np,json,hashlib,sys,struct,subprocess,vtk
D=P('recovery1229-0430/p53');W=P('recovery1229-0500/p53-tip-lp3');R=json.load(open(D/'receipt.json'));L=json.load(open(W/'screen.json'));H=lambda b:hashlib.sha256(b).hexdigest();s=.00555
mod=P('user-review-1222/2230/original-guards');sys.path.insert(0,str(mod));from linear_shared_feature import certify_shared
ns={};pr=mod/'linear_swept_separation.py';exec(compile(pr.read_text().replace('from rtree.index import Index,Property',''),str(pr),'exec'),ns);cert=ns['certify_batch'];EPS=ns['EPS'];exe=P('recovery1530/work/cross_bvh')
src=P('recovery1227-2300/work/center_mutual2300.py').read_text();a=src.index('def pairs(');b=src.index('def report(',a);exec(compile(src[a:b],'independent verified pair bvh','exec'))
def read(row,k,t):
 r=row[k];b=(D/r['file']).read_bytes();assert H(b)==r['sha'];return np.frombuffer(b,t)
def detail(tag,a,b):
 x,u,n=a;y,v,m=b
 return {'id':tag,'stockIntersections':len(x),'candidateIntersections':len(y),'newIntersections':len(y-x),'removedIntersections':len(x-y),'addedPairs':[list(z)for z in sorted(y-x)],'stockUnresolved':len(u),'candidateUnresolved':len(v),'newUnresolved':len(v-u),'newUnresolvedPairs':[list(z)for z in sorted(v-u)],'stockAABBs':n,'candidateAABBs':m}
def shared_check(Q,B,F,affected):
 inc={}
 for i,f in enumerate(F):
  for x in f:inc.setdefault(int(x),[]).append(i)
 pp=np.array(sorted({tuple(sorted((int(i),j)))for i in affected for x in F[i]for j in inc[int(x)]if i!=j}),int)
 fa=F[pp[:,0]];fb=F[pp[:,1]];m=fa[:,:,None]==fb[:,None,:];ma=m.any(2);mb=m.any(1);count=ma.sum(1);assert np.array_equal(count,mb.sum(1));rows=[]
 for k in [1,2]:
  ok=count==k;ij=pp[ok];aa=fa[ok];bb=fb[ok];s0=ma[ok];s1=mb[ok];S=aa[s0].reshape(-1,k);A=aa[~s0].reshape(-1,3-k);C=bb[~s1].reshape(-1,3-k);res=[]
  for Z in [Q,B]:
   fail=set()
   for i in range(0,len(ij),4096):
    f,_=certify_shared(Z,Z,S[i:i+4096],A[i:i+4096],C[i:i+4096],max_depth=0);fail.update(tuple(x)for x in ij[i:i+4096][list(f.keys())])
   res.append(fail)
  a,b=res;rows.append(dict(id=f'self-shared-{k}',pairs=len(ij),stockUnresolved=len(a),candidateUnresolved=len(b),newUnresolved=len(b-a),removedUnresolved=len(a-b),newUnresolvedPairs=[list(map(int,z))for z in sorted(b-a)]))
 return rows
out={'scope':__doc__,'rows':[],'complete':False,'releaseReady':False}
for rec in L['rows']:
 e=rec['elev'];pose=next(x for x in R['source']if x['elev']==e);src={x['id']:x for x in pose['rows']};p=src['v60DeltPost'];Q0=read(p,'positions','<f4').reshape(-1,3);Q=Q0.astype(float)/s;F=read(p,'faces','<u4').reshape(-1,3).astype(int);w=read(p,'weights','<f4');pin=(w==0)|(w==1)
 # Every shape/bone-selected candidate from the prior exact Float32 screen.
 for c in rec['regionTrials']:
  k=c['selected']
  if not k:continue
  raw=(W/k['file']).read_bytes();assert H(raw)==k['sha'];B0=np.frombuffer(raw,'<f4').reshape(-1,3);assert np.array_equal(Q0[pin],B0[pin]);B=B0.astype(float)/s;changes=(B0!=Q0).any(1);affected=np.flatnonzero(changes[F].any(1));print('candidate',e,k['file'],len(affected),flush=True);rows=[]
  for id in sorted(src):
   if id=='v60DeltPost':continue
   other=read(src[id],'positions','<f4').reshape(-1,3).astype(float)/s;G=read(src[id],'faces','<u4').reshape(-1,3).astype(int)
   rows.append(detail(id,hits(Q,F,other,G),hits(B,F,other,G)))
  rows.append(detail('self-nonadjacent',hits(Q,F,Q,F,True),hits(B,F,B,F,True)));rows+=shared_check(Q,B,F,affected)
  fresh=sum(x.get('newIntersections',0)for x in rows);unknown=sum(x.get('newUnresolved',0)for x in rows)
  row={'elev':e,'candidateFile':k['file'],'candidateSha':k['sha'],'changedVertices':int(changes.sum()),'affectedFaces':len(affected),'pinCount':int(pin.sum()),'newIntersections':fresh,'newUnresolved':unknown,'allRelativeStaticPairPass':fresh==0 and unknown==0,'rows':rows}
  out['rows'].append(row);(W/'pair-screen.json').write_text(json.dumps(out,indent=2));print('PAIR_RESULT',e,k['file'],fresh,unknown,[(x['id'],x.get('newIntersections',0),x.get('newUnresolved',0))for x in rows if x.get('newIntersections',0)or x.get('newUnresolved',0)],flush=True)
out['complete']=True;(W/'pair-screen.json').write_text(json.dumps(out,indent=2))

