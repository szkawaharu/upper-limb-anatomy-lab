"""Exact raw-index patch transfer from actual previous linear mesh to repaired
rest-safe topology. Independent absolute source pins, shape, contact and changed-face pair checks."""
from pathlib import Path as P
import numpy as np,json,hashlib,sys,struct,subprocess,vtk
W=P('recovery1229-0530');D=P('recovery1229-0430/p53');L=W/'bone-lp2';R=json.load(open(D/'receipt.json'));s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();OUT=W/'restsafe-bone';OUT.mkdir(exist_ok=True)
fc=(W/'fixed_contact0530.py').read_text();exec(compile(fc[:fc.index('rows=[]')],'verified bone helper','exec'))
mod=P('user-review-1222/2230/original-guards');sys.path.insert(0,str(mod));from linear_shared_feature import certify_shared
ns={};pr=mod/'linear_swept_separation.py';exec(compile(pr.read_text().replace('from rtree.index import Index,Property',''),str(pr),'exec'),ns);cert=ns['certify_batch'];EPS=ns['EPS'];exe=P('recovery1530/work/cross_bvh')
src=P('recovery1227-2300/work/center_mutual2300.py').read_text();a=src.index('def pairs(');b=src.index('def report(',a);exec(compile(src[a:b],'verified exact broad phase','exec'))
p=(W/'bone_lp_pairs0530.py').read_text();a=p.index('def details(');b=p.index('rows=[]\nfor rec',a);exec(compile(p[a:b],'verified relative shared and pair checks','exec'))
old=np.load(P('recovery1229-0500/link-candidates/v60DeltPost-link.npz'));new=np.load(W/'link-restsafe/v60DeltPost-link.npz');mapping={int(i):j for j,i in enumerate(new['rawIndices'])};X=new['positionsMm'];F=new['faces'].astype(int);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def area(x):return np.cross(x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]])
norm=lambda x:np.linalg.norm(x,axis=-1);exc=lambda x:np.maximum(.5-x,0)+np.maximum(x-2,0);A0=norm(area(X));E0=norm(X[E[:,0]]-X[E[:,1]])
rows=[]
for rec in json.load(open(L/'receipt.json'))['rows']:
 e=rec['elev'];pose=next(x for x in R['source']if x['elev']==e);src=next(x for x in pose['rows']if x['id']=='v60DeltPost');w=np.frombuffer((D/src['weights']['file']).read_bytes(),'<f4')[new['clusterIndices']];pin=(w==0)|(w==1)
 oldY=np.fromfile(W/'direct'/f'{e}-v60DeltPost-linear.f32','<u4').reshape(-1,3);rawY=(W/'restsafe-actual'/f'{e}-v60DeltPost-linear.f32').read_bytes();Ybits=np.frombuffer(rawY,'<u4').reshape(-1,3);Y=Ybits.view('<f4').astype(float)/s;ar=norm(area(Y))/A0;er=norm(Y[E[:,0]]-Y[E[:,1]])/E0
 bones={k:Bone(fn,pose['meta']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
 camera=pose['meta']['camera'];Q=np.array(pose['meta']['pv']).reshape(4,4)
 def proj(V):
  a=np.c_[V*s,np.ones(len(V))]@Q;return (.5+.5*a[:,0]/a[:,3])*camera['w']
 for tr in rec['rows']:
  z=tr['selected']
  if not z:continue
  cb=(L/z['file']).read_bytes();assert H(cb)==z['sha'];c=np.frombuffer(cb,'<u4').reshape(-1,3);ix=np.flatnonzero((c!=oldY).any(1));rawIds=old['rawIndices'][ix];j=np.array([mapping[int(x)]for x in rawIds]);assert np.array_equal(oldY[ix],Ybits[j])and not pin[j].any()
  out=Ybits.copy();out[j]=c[ix];B=out.view('<f4').astype(float)/s;assert np.array_equal(out[pin],Ybits[pin]);affected=np.flatnonzero((B!=Y).any(1)[F].any(1));a=norm(area(B))/A0;ee=norm(B[E[:,0]]-B[E[:,1]])/E0
  record={'elev':e,'fromFile':z['file'],'oldCandidateSha':z['sha'],'actualRestSafeBaseSha':H(rawY),'candidateSha':H(out.tobytes()),'rawIds':rawIds.tolist(),'indices':j.tolist(),'exactOriginalPoseBitsAllMatched':True,'fixedRawExact':True,'moved':len(j),'areaWorse':int((exc(a)>exc(ar)+1e-5).sum()),'newArea':int(((exc(a)>0)&(exc(ar)==0)).sum()),'edgeWorse':int((exc(ee)>exc(er)+1e-5).sum()),'newEdge':int(((exc(ee)>0)&(exc(er)==0)).sum()),'inverted':int((np.einsum('ij,ij->i',area(Y),area(B))<0).sum()),'extentBefore':float(proj(Y).min()),'extentAfter':float(proj(B).min()),'shapeAreaBad':int((exc(a)>0).sum()),'shapeEdgeBad':int((exc(ee)>0).sum()),'bone':{},'pairs':[]}
  bar=np.array([[i/8,j/8,1-(i+j)/8]for i in range(9)for j in range(9-i)])
  def sample(V):return np.r_[V,V[E].mean(1),V[F].mean(1),(V[F[affected,None]]*bar[None,:,:,None]).sum(2).reshape(-1,3)]
  S=sample(X);Ysample=sample(Y);Bsample=sample(B)
  for k,b in bones.items():
   sr=np.maximum(-b.signed(S,False),0);oldp=np.maximum(-b.signed(Ysample),0)-sr;newp=np.maximum(-b.signed(Bsample),0)-sr;record['bone'][k]={'beforeMax':float(oldp.max()),'afterMax':float(newp.max()),'new':int(((newp>.1)&(oldp<=.1)).sum()),'worse':int((newp>np.maximum(.1,oldp)+1e-6).sum())}
  for x in pose['rows']:
   if x['id']=='v60DeltPost':continue
   V=np.frombuffer((D/x['positions']['file']).read_bytes(),'<f4').reshape(-1,3).astype(float)/s;G=np.frombuffer((D/x['faces']['file']).read_bytes(),'<u4').reshape(-1,3).astype(int);a=details(hits(Y,F,V,G),hits(B,F,V,G));a['id']=x['id'];record['pairs'].append(a)
  a=details(hits(Y,F,Y,F,True),hits(B,F,B,F,True));a['id']='self';record['pairs'].append(a)
  for (k,a),(j2,b)in zip(shared(Y,F,affected),shared(B,F,affected)):record['pairs'].append({'id':f'shared{k}','newUnresolved':len(b-a),'newIntersections':0,'newUnresolvedPairs':[list(x)for x in sorted(b-a)]})
  record['newIntersections']=sum(x.get('newIntersections',0)for x in record['pairs']);record['newUnresolved']=sum(x.get('newUnresolved',0)for x in record['pairs'])
  record['relativeStaticPass']=not any(record[k] for k in ['areaWorse','newArea','edgeWorse','newEdge','inverted','newIntersections','newUnresolved']) and all(not x['new']and not x['worse']for x in record['bone'].values()) and record['extentBefore']==record['extentAfter']
  if record['relativeStaticPass']:
   file=OUT/f'{e}-{z["file"]}';file.write_bytes(out.tobytes());record['candidateFile']=file.name;record['deltaUint32']=np.c_[j,out[j]].tolist()
  rows.append(record);print(e,z['file'],record['relativeStaticPass'],record['newIntersections'],record['newUnresolved'],record['bone'],record['areaWorse'],record['edgeWorse'],flush=True);(OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2,default=lambda x:int(x)))
