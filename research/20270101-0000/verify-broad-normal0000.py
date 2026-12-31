"""Independent nonlinear source-relative, barycentric interpolated normal
comparison for every actual broad-band witness (not only optimized pairs).
Source points and topology must be exact. This is not actual rendering."""
from pathlib import Path
import json,gzip,sys,hashlib,numpy as np
D=Path('../grid1400');G=Path('../grid0000');base='direct-close-dual2330';tag=sys.argv[1];H=lambda b:hashlib.sha256(b).hexdigest()
def norm(a):return a/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-30)
def vn(V,F):
 T=V[F];a=np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]);raw=np.zeros_like(V)
 for j in range(3):np.add.at(raw,F[:,j],a)
 return norm(raw)
def angle(a,b):return np.rad2deg(np.arccos(np.clip(np.sum(a*b,axis=-1),-1,1)))
w=json.load(gzip.open(G/'broad-band-witnesses0000.json.gz'));pick=json.load(gzip.open(G/'broad-normal-selected0000.json.gz'));selected={(q['muscle'],tuple(q['facePair']),q['view'],tuple(map(tuple,q['pixelPair'])))for q in pick}
rows=[]
for k in ['v60DeltMid','v60DeltPost']:
 def read(t):
  P=D/(t+'-parts');r=next(x for x in json.load(open(P/'receipt.json'))['rows']if x['id']==k)
  def rd(n,typ,h,dim=3):
   b=(P/f'{k}-{n}.bin').read_bytes();assert H(b)==r[h];return np.frombuffer(b,typ).reshape(-1,dim)
  return rd('source-mm','<f8','sourceMmSHA'),rd('decoded','<f8','decodedSHA'),rd('faces','<u4','facesSHA'),rd('parents','<u4','parentSHA',1)
 X,A,F,p=read(base);XX,B,FF,pp=read(tag);assert np.array_equal(X,XX)and np.array_equal(F,FF)and np.array_equal(p,pp)
 n=[vn(X,F),vn(A,F),vn(B,F)];out=[]
 for q in w:
  if q['muscle']!=k:continue
  f=np.array(q['facePair']);b=np.array(q['baryPair']);a=[norm(np.einsum('ij,ijk->ik',b,v[F[f]]))for v in n];src,before,after=[float(angle(v[0],v[1]))for v in a];assert abs(src-q['sourceNormalAngle'])<1e-6 and abs(before-q['poseNormalAngle'])<1e-6
  out.append(dict(view=q['view'],facePair=q['facePair'],pixelPair=q['pixelPair'],weighted=abs(q['actualLumaDelta'])*max(before-src-4,0)**.8/(1+q['sourceDistanceMm']*.1),source=src,before=before,after=after,selected=(k,tuple(f),q['view'],tuple(map(tuple,q['pixelPair'])))in selected))
 def summary(group):
  z=np.array([[x['source'],x['before'],x['after'],x['weighted']]for x in group]);a=np.maximum(z[:,1:3]-z[:,0,None],0);diff=a[:,1]-a[:,0];wt=z[:,3];return dict(n=len(z),improved=int((diff<-1e-5).sum()),worsened=int((diff>1e-5).sum()),excessMean=a.mean(0).tolist(),weightedExcessMean=(np.sum(a*wt[:,None],axis=0)/wt.sum()).tolist(),maxExcess=a.max(0).tolist(),worstWorsening=float(diff.max()))
 sm=dict(all=summary(out),selected=summary([q for q in out if q['selected']]),unselected=summary([q for q in out if not q['selected']]),view45=summary([q for q in out if q['view']==45]),view0=summary([q for q in out if q['view']==0]));rows.append(dict(muscle=k,summary=sm,witnesses=out));print(k,sm,flush=True)
(G/(tag+'-broad-normal-proof0000.json')).write_text(json.dumps(dict(scope=__doc__,base=base,candidate=tag,rows=rows,releaseReady=False),indent=2))
