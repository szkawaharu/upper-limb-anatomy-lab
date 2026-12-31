"""Analytic gradient of actual barycentrically interpolated area-weighted
vertex normal cosine, for pairs with a deformation-associated broader
shading change and local source distance. Natural source angle is a
reference, not a target to erase. Independent hard geometry gates remain."""
from pathlib import Path
import json,gzip,sys,os,collections,numpy as np,hashlib
D=Path('../grid1400');G=Path('../grid0000');S=.00555;R=Path('research/20261231-2330');tag='direct-close-dual2330';z=np.load(D/(tag+'.npz'));Y=z['field'];owners=np.union1d(z['pinScapula'],z['pinHumerus']);src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')])
wits=json.load(gzip.open(G/'broad-band-witnesses0000.json.gz'));assert json.load(open(G/'broad-band-0000.json'))['tag']==tag
cap=int(os.environ.get('QA_BROAD_CAP','180'));scope=os.environ.get('QA_BROAD_SCOPE','central')
def normalize(a):return a/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-30)
def grad(V,F,n,raw,offset,adj,face,bary,other,gradient):
 ids=F[face];bary=np.asarray(bary);s=bary@n[ids];u=s/np.linalg.norm(s);gs=(other-u*(other@u))/np.linalg.norm(s)
 for a,b in zip(ids,bary):
  if abs(b)<1e-12:continue
  norm=np.linalg.norm(raw[a]);g=b*(gs-n[a]*(n[a]@gs))/norm
  ff=adj[offset[a]:offset[a+1]];ix=F[ff];T=V[ix];u0=T[:,1]-T[:,0];v0=T[:,2]-T[:,0]
  gb=np.cross(v0,g);gc=np.cross(g,u0);ga=-gb-gc
  np.add.at(gradient,ix[:,0],ga);np.add.at(gradient,ix[:,1],gb);np.add.at(gradient,ix[:,2],gc)
def rawNormals(V,F):
 T=V[F];n=np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]);raw=np.zeros_like(V)
 for j in range(3):np.add.at(raw,F[:,j],n)
 return raw
def score(q):return abs(q['actualLumaDelta'])*max(q['poseNormalAngle']-q['sourceNormalAngle']-4,0)**.8/(1+q['sourceDistanceMm']*.1)
def center(q):
 x,y=np.mean(q['pixelPair'],0)
 return scope=='all' or (200<=y<=485 and x>=200)
rows=[];summary=[];selectedSave=[]
for k in ['v60DeltMid','v60DeltPost']:
 P=D/(tag+'-parts');r=next(x for x in json.load(open(P/'receipt.json'))['rows']if x['id']==k)
 def read(name,t,p):b=(P/f'{k}-{name}.bin').read_bytes();assert hashlib.sha256(b).hexdigest()==r[p];return np.frombuffer(b,t).reshape(-1,3)
 X=read('source-mm','<f8','sourceMmSHA');V=read('decoded','<f8','decodedSHA')/S;F=read('faces','<u4','facesSHA');a=rawNormals(V,F);n=normalize(a);aa=normalize(rawNormals(X,F))
 ix=F.ravel();order=np.argsort(ix,kind='stable');adj=np.repeat(np.arange(len(F)),3)[order];offset=np.r_[0,np.cumsum(np.bincount(ix,minlength=len(V)))];
 eligible=[q for q in wits if q['muscle']==k and center(q)];picked=[];seen=set();bucket=collections.Counter()
 for q in sorted(eligible,key=score,reverse=True):
  key=tuple(sorted(q['facePair']));x,y=np.mean(q['pixelPair'],0);b=(q['view'],int(x//24),int(y//24))
  if key in seen or bucket[b]>=5:continue
  bucket[b]+=1;seen.add(key);picked.append(q)
  if len(picked)>=cap:break
 Gv=np.zeros_like(V);checks=[]
 for qi,q in enumerate(picked):
  f0,f1=q['facePair'];b0,b1=np.asarray(q['baryPair']);v0=normalize(b0@n[F[f0]]);v1=normalize(b1@n[F[f1]])
  srcAng=float(np.rad2deg(np.arccos(np.clip(normalize(b0@aa[F[f0]])@normalize(b1@aa[F[f1]]),-1,1))))
  poseAng=float(np.rad2deg(np.arccos(np.clip(v0@v1,-1,1))))
  assert abs(srcAng-q['sourceNormalAngle'])<1e-6 and abs(poseAng-q['poseNormalAngle'])<1e-6,(srcAng,poseAng,q)
  local=np.zeros_like(V);grad(V,F,n,a,offset,adj,f0,b0,v1,local);grad(V,F,n,a,offset,adj,f1,b1,v0,local)
  norm=np.linalg.norm(local);assert norm>1e-10
  if qi<2:
   direction=local/norm
   def cos_at(U):
    nn=normalize(rawNormals(U,F));return float(normalize(b0@nn[F[f0]])@normalize(b1@nn[F[f1]]))
   eps=1e-5;fd=(cos_at(V+eps*direction)-cos_at(V-eps*direction))/(2*eps);rel=abs(fd-norm)/norm;assert rel<2e-5,(fd,norm,rel)
   checks.append(dict(analytic=norm,finiteDifference=fd,relativeError=rel))
  Gv+=local*score(q)/norm;selectedSave.append(q)
 pts=np.flatnonzero(np.linalg.norm(Gv,axis=1)>1e-10);j,w=weights(X[pts],z['lo'],z['n'],float(z['step']));free=((~np.isin(j,owners))&(w>1e-12)).any(1);mag=np.linalg.norm(Gv[pts],axis=1)
 for i in np.flatnonzero(free):
  v=int(pts[i]);g=Gv[v];rows.append(dict(muscle=k,source=X[v].tolist(),current=V[v].tolist(),safeDelta=(g/np.linalg.norm(g)).tolist(),safeAlpha=1.,visibilityWeight=float(mag[i]),sourceVertex=v,guideGroup='broad-normal'))
 summary.append(dict(muscle=k,eligible=len(eligible),selected=len(picked),vertices=len(pts),free=int(free.sum()),sampleDerivativeChecks=checks))
 print(summary[-1],flush=True)
# The previously actual-supported source-ray goal contributes a bounded
# soft residual. Re-evaluate on the exact dual field, never move attachments.
old=json.load(open(R/'refreshed-guide-safe2330.json'));assert old['candidate']=='direct-combined-crease2300';o=np.load(D/(old['candidate']+'.npz'));assert all(np.array_equal(z[k],o[k])for k in ['lo','n','step','pinScapula','pinHumerus'])
rays=[q for q in old['rows']if q['safeAlpha']>.1];rayRows=[]
for q in rays:
 j,w=weights(np.asarray([q['source']]),z['lo'],z['n'],float(z['step']));j=j[0];w=w[0];prev=np.einsum('i,ij->j',w,(Y-o['field'])[j]);target=np.asarray(q['safeDelta'])-prev
 if np.linalg.norm(target)<.05:continue
 # Never request a backward displacement after overshooting prior safe guide.
 if target@np.asarray(q['safeDelta'])<=0:continue
 r=dict(q);r['current']=(np.asarray(q['current'])+prev).tolist();r['safeDelta']=target.tolist();r['safeAlpha']=1.;r['visibilityWeight']=float(q['visibilityWeight']/(2+np.hypot(q['transverseMm'],min(q['alongMm'],0))));r['guideGroup']='ray-residual';rayRows.append(r)
weights0=np.array([q['visibilityWeight']for q in rows]);weights1=np.array([q['visibilityWeight']for q in rayRows]);share=float(os.environ.get('QA_RAY_WEIGHT','.22'))
for q,v in zip(rows,weights0*(1-share)/weights0.sum()):q['visibilityWeight']=float(v)
for q,v in zip(rayRows,weights1*share/weights1.sum()):q['visibilityWeight']=float(v)
out=dict(scope=__doc__,kind='crease',candidate=tag,region=scope,groupWeight={'normal':1-share,'ray':share},counts={'normal':len(rows),'ray':len(rayRows)},rows=rows+rayRows,summary=summary,releaseReady=False);print(out['counts'],out['groupWeight'])
(G/'broad-normal-guide0000.json').write_text(json.dumps(out,indent=2))
(G/'broad-normal-selected0000.json.gz').write_bytes(gzip.compress(json.dumps(selectedSave,separators=(',',':')).encode(),mtime=0))
