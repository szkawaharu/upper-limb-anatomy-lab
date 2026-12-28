"""Static 90-degree, linear blending of both accepted 0.15 mm patches.
Relative separation only for previously certified pairs, exact source bytes.
Not shoulder-motion certification, not all-body absolute/contact/volume proof."""
from pathlib import Path as P
import numpy as np,json,hashlib,sys,struct,subprocess
W=P('recovery1229-0300')
# Exact independent source loading and three already precise meshes.
t=P('recovery1229-0100/all90-mutual.py').read_text()
exec(compile(t[t.index('from pathlib'):t.index('mod=P')].replace("W=P('recovery1229-0100');","W0=P('recovery1229-0100');").replace("pin=J(W/","pin=J(W0/"),'exact source','exec'))
mod=P('user-review-1222/2230/original-guards');sys.path.insert(0,str(mod));from linear_shared_feature import certify_shared
ns={};pr=mod/'linear_swept_separation.py';exec(compile(pr.read_text().replace('from rtree.index import Index,Property',''),str(pr),'exec'),ns);cert=ns['certify_batch'];EPS=ns['EPS'];exe=P('recovery1530/work/cross_bvh')
proof=J(P('recovery1229-0230/simultaneous-local-proof.json')); patches={};report={'scope':__doc__,'patches':[],'pairRows':[],'sharedRows':[],'releaseReady':False}
def save():(W/'simultaneous-linear-relative.json').write_text(json.dumps(report,indent=2))
def candidates(A0,A1,B0,B1):
 a=np.ascontiguousarray(np.c_[np.minimum(A0.min(1),A1.min(1)),np.maximum(A0.max(1),A1.max(1))],dtype='<f8')
 b=np.ascontiguousarray(np.c_[np.minimum(B0.min(1),B1.min(1)),np.maximum(B0.max(1),B1.max(1))],dtype='<f8')
 raw=subprocess.run([str(exe)],input=struct.pack('<IId',len(a),len(b),EPS)+a.tobytes()+b.tobytes(),stdout=subprocess.PIPE,check=True).stdout
 return np.frombuffer(raw,dtype='<u4').reshape(-1,2).astype(int)
def extrema_polynomial(c):
 # Squared norm polynomial extrema over t in [0,1].
 v=[np.polynomial.polynomial.polyval(0,c),np.polynomial.polynomial.polyval(1,c)]
 dc=np.polynomial.polynomial.polyder(c)
 for t in np.polynomial.polynomial.polyroots(dc):
  if abs(t.imag)<1e-10 and 0<t.real<1:v.append(np.polynomial.polynomial.polyval(t.real,c))
 return np.sqrt(max(0,min(v))),np.sqrt(max(v))
def deficits(a):return max(.5-a,0,a-2)
for r in proof['rows']:
 id=r['id'];X,F,Q=stock[id];p=pose['files'][id];raw=(S/p['name']).read_bytes();assert H(raw)==r['baseSHA'];u=np.frombuffer(raw,'<u4').copy().reshape(-1,3)
 for i,a,b,c in r['deltaUint32']:u[int(i)]=[int(a),int(b),int(c)]
 assert H(u.tobytes())==r['candidateSHA'];Z=u.view('<f4').astype(float)/s;change=(Z!=Q).any(1);aff=np.flatnonzero(change[F].any(1));patches[id]=(X,F,Q,Z,aff)
 d=Z-Q;E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);E=E[change[E].any(1)]
 stats={}
 for kind,inds in [('area',F[aff]),('edge',E)]:
  worse=[];new=[];maxw=0.
  for k,ix in enumerate(inds):
   if kind=='area':
    a,b=Q[ix[1:]]-Q[ix[0]];da,db=d[ix[1:]]-d[ix[0]];v=np.array([np.cross(a,b),np.cross(da,b)+np.cross(a,db),np.cross(da,db)]);den=N(np.cross(*(X[ix[1:]]-X[ix[0]])))
   else:
    v=np.array([Q[ix[1]]-Q[ix[0]],d[ix[1]]-d[ix[0]]]);den=N(X[ix[1]]-X[ix[0]])
   c=np.sum([np.convolve(v[:,j],v[:,j]) for j in range(3)],axis=0);lo,hi=extrema_polynomial(c);base=deficits(N(v[0])/den);worst=max(deficits(lo/den),deficits(hi/den));maxw=max(maxw,worst-base)
   if worst>base+1e-5:worse.append(k)
   if base==0 and worst>1e-5:new.append(k)
  stats[kind]={'elements':len(inds),'worse':len(worse),'new':len(new),'maxWorsenedDeficit':maxw,'indicesWorse':worse}
 report['patches'].append({'id':id,'base':r['baseSHA'],'candidate':r['candidateSHA'],'changed':int(change.sum()),'affectedFaces':len(aff),'continuousExtrema':stats})
save()
def relative_pair(id,other,selfpair=False):
 X,F,Q,Z,A=patches[id]
 if other in patches:Y,G,R,T,B=patches[other]
 else:Y,G,R=regions[other];T=R;B=np.array([],int)
 # Changed faces on either side must be included. For same body, canonical pairs.
 ij=candidates(Q[F[A]],Z[F[A]],R[G],T[G]);ij=np.c_[A[ij[:,0]],ij[:,1]]
 if len(B) and not selfpair:
  jk=candidates(Q[F],Z[F],R[G[B]],T[G[B]]);ij=np.unique(np.concatenate([ij,np.c_[jk[:,0],B[jk[:,1]]]]),axis=0)
 if selfpair:
  ij=np.unique(np.sort(ij,axis=1),axis=0);ij=ij[ij[:,0]!=ij[:,1]]
  ij=ij[~(F[ij[:,0],:,None]==G[ij[:,1],None,:]).any((1,2))]
 n=0;baseline=[];new=[];deep=0;ct=0;mg=float('inf')
 for st in range(0,len(ij),1024):
  q=ij[st:st+1024];a0=Q[F[q[:,0]]];b0=R[G[q[:,1]]];a1=Z[F[q[:,0]]];b1=T[G[q[:,1]]]
  fail,_=cert(a0,a0,b0,b0,max_depth=0);baseline+=q[list(fail)].tolist()
  keep=np.array([i for i in range(len(q)) if i not in fail],int);n+=len(keep)
  fail2,meta=cert(a0[keep],a1[keep],b0[keep],b1[keep],max_depth=12)
  new+=q[keep[list(fail2)]].tolist();deep=max(deep,meta['maxDepth']);ct+=meta['intervalTests'];g=meta['minCertifiedProjectionGapMm']
  if g is not None:mg=min(mg,g)
 row={'id':id,'other':other,'nonadjacentSelf':selfpair,'sweptAABBs':len(ij),'baselineUnresolved':len(baseline),'baseUnresolvedPairs':baseline,'previouslySeparated':n,'newUnresolved':len(new),'newPairs':new,'intervalTests':ct,'maxDepth':deep,'minProjectionGapMm':None if not np.isfinite(mg) else mg}
 print('PAIR',id,other,len(ij),len(baseline),len(new),flush=True);report['pairRows'].append(row);save()
for id in patches:
 for other in regions:
  if id==other:relative_pair(id,other,True)
  elif other in patches and id>other:continue
  else:relative_pair(id,other)
for id,(X,F,Q,Z,A) in patches.items():
 inc={}
 for i,face in enumerate(F):
  for x in face:inc.setdefault(int(x),[]).append(i)
 pp=np.array(sorted({tuple(sorted((int(i),j))) for i in A for x in F[i] for j in inc[int(x)] if i!=j}),int)
 fa=F[pp[:,0]];fb=F[pp[:,1]];m=fa[:,:,None]==fb[:,None,:];ma=m.any(2);mb=m.any(1);count=ma.sum(1);assert np.array_equal(count,mb.sum(1))
 for k in [1,2]:
  ok=count==k;q=pp[ok];aa=fa[ok];bb=fb[ok];s0=ma[ok];s1=mb[ok];SS=aa[s0].reshape(-1,k);AA=aa[~s0].reshape(-1,3-k);BB=bb[~s1].reshape(-1,3-k)
  f,_=certify_shared(Q,Q,SS,AA,BB,max_depth=0);keep=np.array([i for i in range(len(q)) if i not in f],int)
  bad,meta=certify_shared(Q,Z,SS[keep],AA[keep],BB[keep],max_depth=12)
  row={'id':id,'shared':k,'pairs':len(q),'baselineUnresolved':len(f),'previouslySeparated':len(keep),'newUnresolved':len(bad),'newPairs':q[keep[list(bad)]].tolist(),**meta};print('SHARED',id,k,row['pairs'],row['baselineUnresolved'],row['newUnresolved'],flush=True);report['sharedRows'].append(row);save()
 report['sharedRows'].append({'id':id,'shared':3,'duplicateFaces':int((count==3).sum()),'scope':'same vertex indices; not independently separated'})
report['complete']=len(report['pairRows'])==33 and len(report['sharedRows'])==6;report['relativePassed']=report['complete'] and all(x.get('newUnresolved',0)==0 for x in report['pairRows']+report['sharedRows']) and all(not any(q['worse'] or q['new'] for q in x['continuousExtrema'].values())for x in report['patches']);save();print('COMPLETE',report['complete'],report['relativePassed'],flush=True)

