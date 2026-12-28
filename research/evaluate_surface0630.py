"""Independent static candidate screening: actual 101 posterior raw-linear baseline
vs candidate on same repaired rest topology; exact pins, shape, sampled bone, all muscle pairs."""
from pathlib import Path as P
import numpy as np,json,hashlib,sys,struct,subprocess,vtk
W=P('recovery1229-0530');D=P('recovery1229-0430/p53');O=P('recovery1229-0630');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
fc=(W/'fixed_contact0530.py').read_text();exec(compile(fc[:fc.index('rows=[]')],'verified bone helper','exec'))
mod=P('user-review-1222/2230/original-guards');sys.path.insert(0,str(mod));from linear_shared_feature import certify_shared
ns={};pr=mod/'linear_swept_separation.py';exec(compile(pr.read_text().replace('from rtree.index import Index,Property',''),str(pr),'exec'),ns);cert=ns['certify_batch'];EPS=ns['EPS'];exe=P('recovery1530/work/cross_bvh')
src=P('recovery1227-2300/work/center_mutual2300.py').read_text();a=src.index('def pairs(');b=src.index('def report(',a);exec(compile(src[a:b],'verified exact broad phase','exec'))
p=(W/'bone_lp_pairs0530.py').read_text();a=p.index('def details(');b=p.index('rows=[]\nfor rec',a);exec(compile(p[a:b],'verified relative shared and pair checks','exec'))
N=np.load(W/'link-restsafe/v60DeltPost-link.npz');X=N['positionsMm'];F=N['faces'].astype(int);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);e=101;pose=next(x for x in R['source']if x['elev']==e);src=next(x for x in pose['rows']if x['id']=='v60DeltPost');w=np.frombuffer((D/src['weights']['file']).read_bytes(),'<f4')[N['clusterIndices']];pin=(w==0)|(w==1)
base=(W/'restsafe-actual/101-v60DeltPost-linear.f32').read_bytes();Y=np.frombuffer(base,'<f4').reshape(-1,3).astype(float)/s;norm=lambda x:np.linalg.norm(x,axis=-1);exc=lambda x:np.maximum(.5-x,0)+np.maximum(x-2,0)
def area(x):return np.cross(x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]])
A0=norm(area(X));E0=norm(X[E[:,0]]-X[E[:,1]]);ar=norm(area(Y))/A0;er=norm(Y[E[:,0]]-Y[E[:,1]])/E0
bones={k:Bone(fn,pose['meta']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
def sample(V):return np.r_[V,V[E].mean(1),V[F].mean(1)]
S=sample(X);Ysample=sample(Y);baseBone={}
for k,b in bones.items():
 sr=np.maximum(-b.signed(S,False),0);baseBone[k]=(sr,np.maximum(-b.signed(Ysample),0)-sr)
Q=np.array(pose['meta']['pv']).reshape(4,4)
def proj(X):
 z=np.c_[X*s,np.ones(len(X))]@Q;return (.5+.5*z[:,0]/z[:,3])*pose['meta']['camera']['w']
out=[]
for f in sys.argv[1:]:
 f=P(f);raw=f.read_bytes();B=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s;assert B.shape==Y.shape and np.array_equal(B[pin],Y[pin]);a=norm(area(B))/A0;ee=norm(B[E[:,0]]-B[E[:,1]])/E0
 row={'candidate':str(f),'sha':H(raw),'fixedExact':True,'areaBad':int((exc(a)>0).sum()),'baseAreaBad':int((exc(ar)>0).sum()),'newArea':int(((exc(ar)==0)&(exc(a)>0)).sum()),'relativeAreaWorse':int((exc(a)>exc(ar)+1e-5).sum()),'edgeBad':int((exc(ee)>0).sum()),'baseEdgeBad':int((exc(er)>0).sum()),'newEdge':int(((exc(er)==0)&(exc(ee)>0)).sum()),'relativeEdgeWorse':int((exc(ee)>exc(er)+1e-5).sum()),'extentBefore':float(proj(Y).min()),'extentAfter':float(proj(B).min()),'rmsMoveMm':float(np.sqrt(np.mean(norm(B-Y)**2))),'maxMoveMm':float(norm(B-Y).max()),'bone':{},'pairs':[]}
 for k,b in bones.items():
  sr,old=baseBone[k];new=np.maximum(-b.signed(sample(B)),0)-sr;row['bone'][k]={'beforeMax':float(old.max()),'afterMax':float(new.max()),'beforeCount':int((old>.1).sum()),'afterCount':int((new>.1).sum()),'new':int(((new>.1)&(old<=.1)).sum()),'worse':int((new>np.maximum(.1,old)+1e-6).sum())}
 print('screen',json.dumps({k:v for k,v in row.items()if k!='pairs'}),flush=True)
 # all changed faces; does not assert full static pass if pre-existing issues remain.
 if '--pair' in str(O/'pair-enabled'):pass
 affected=np.flatnonzero((B!=Y).any(1)[F].any(1));row['affectedFaces']=len(affected)
 for x in pose['rows']:
  if x['id']=='v60DeltPost':continue
  V=np.frombuffer((D/x['positions']['file']).read_bytes(),'<f4').reshape(-1,3).astype(float)/s;G=np.frombuffer((D/x['faces']['file']).read_bytes(),'<u4').reshape(-1,3).astype(int);a=details(hits(Y,F,V,G),hits(B,F,V,G));a['id']=x['id'];row['pairs'].append(a)
 a=details(hits(Y,F,Y,F,True),hits(B,F,B,F,True));a['id']='self';row['pairs'].append(a)
 for (k,a),(j,b) in zip(shared(Y,F,affected),shared(B,F,affected)):row['pairs'].append({'id':f'shared{k}','newUnresolved':len(b-a),'newIntersections':0,'newUnresolvedPairs':[list(x)for x in sorted(b-a)]})
 row['totalNewIntersections']=sum(x.get('newIntersections',0)for x in row['pairs']);row['totalNewUnresolved']=sum(x.get('newUnresolved',0)for x in row['pairs'])
 out.append(row);print('pairs',f,row['totalNewIntersections'],row['totalNewUnresolved'],[(x['id'],x.get('candidateIntersections'),x.get('newIntersections'))for x in row['pairs']if x.get('newIntersections')or x['id']=='self'],flush=True);(O/'contact-final-pairs.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2,default=lambda x:int(x)))
