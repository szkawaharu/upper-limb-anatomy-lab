"""Target visible posterior-deltoid flap at real p53 93/101 degrees, compare
bone-anchored LBS/DQ alternatives and smoothly localize to free target vertices.
Stock source topology/coordinate/weights unchanged. Shape-only screening;
nonpassing or untested contacts/whole body not eligible for publication."""
from pathlib import Path
import hashlib,json
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
P=Path('recovery1229-0430/p53');R=json.loads((P/'receipt.json').read_text());A=json.loads((P/'visible-attribution.json').read_text());O=Path('recovery1229-0430/p53-candidates');O.mkdir(exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);s=.00555
def read(row,k,dtype):
 f=row[k];b=(P/f['file']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype)
def stats(q):
 return {k:float(v) for k,v in zip(['min','p05','median','p95','max'],np.quantile(q,[0,.05,.5,.95,1]))}
def qr(q,x):
 r=q[:3];w=q[3];return x+2*np.cross(r,np.cross(r,x)+w*x)
def mul(a,b):
 return np.r_[a[3]*b[:3]+b[3]*a[:3]+np.cross(a[:3],b[:3]),a[3]*b[3]-np.dot(a[:3],b[:3])]
def rigid(x,B):q=np.array(B['q']);p=np.array(B['p']);rest=np.array(B['rest']);return qr(q,x-rest)+p
def dq(x,w,A,B):
 q1=np.array(A['q']);q2=np.array(B['q']);t1=np.array(A['p'])-qr(q1,np.array(A['rest']));t2=np.array(B['p'])-qr(q2,np.array(B['rest']))
 d1=.5*mul(np.r_[t1,0],q1);d2=.5*mul(np.r_[t2,0],q2)
 if q1@q2<0:q2=-q2;d2=-d2
 r=(1-w[:,None])*q1+w[:,None]*q2;d=(1-w[:,None])*d1+w[:,None]*d2;m=N(r);r/=m[:,None];d/=m[:,None]
 # translation=2*d*conjugate(r) vector
 t=2*(-d[:,3,None]*r[:,:3]+r[:,3,None]*d[:,:3]-np.cross(d[:,:3],r[:,:3]))
 return x+2*np.cross(r[:,:3],np.cross(r[:,:3],x)+r[:,3,None]*x)+t
def smooth(x):
 z=np.clip(x,0,1);return z*z*(3-2*z)
def contact(x,y,w,b):
 radius=21.51355*s;center=np.asarray(b['p']);rest=np.asarray(b['rest']);v=y-center;L=N(v)/radius;L0=N(x-rest)/radius;gate=smooth(w/.12)*smooth((1-w)/.12)
 target=np.maximum(L,np.minimum(L0,1)-s/radius);d=v*(np.divide(target,L,out=np.ones_like(L),where=L>1e-7)-1)[:,None];cap=15*s;return y+d*(gate*np.minimum(1,cap/np.maximum(N(d),1e-12)))[:,None]
def area(x,F):return np.cross(x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]])
def edges(F):return np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def areaR(x,F,a0):return N(area(x,F))/np.maximum(a0,1e-20)
def edgeR(x,E,L):return N(x[E[:,1]]-x[E[:,0]])/np.maximum(L,1e-20)
def excess(x):return np.maximum(.5-x,0)+np.maximum(x-2,0)
def volume(x,F):return float(np.einsum('ij,ij->i',x[F[:,0]],np.cross(x[F[:,1]],x[F[:,2]])).sum()/6)
def proj(x,Q,w,h):
 t=np.c_[x,np.ones(len(x))]@Q;t=t[:,:3]/t[:,3,None];return np.c_[(.5+.5*t[:,0])*w,(.5-.5*t[:,1])*h,-t[:,2]]
results=[]
for e in [93,101]:
 pose=next(a for a in R['source'] if a['elev']==e);meta=pose['meta'];id='v60DeltPost';r=next(a for a in pose['rows'] if a['id']==id);at=next(a for a in A['rows'] if a['elev']==e and a['id']==id)
 X=read(r,'rest','<f4').reshape(-1,3).astype(float);Y=read(r,'positions','<f4').reshape(-1,3).astype(float);F=read(r,'faces','<u4').reshape(-1,3).astype(int);w=read(r,'weights','<f4').astype(float);pin=(w==0)|(w==1);a=meta['bones']['scapula'];b=meta['bones']['humerus'];A0=N(area(X,F));E=edges(F);L=N(X[E[:,1]]-X[E[:,0]]);ar=areaR(Y,F,A0);er=edgeR(Y,E,L);EA=excess(ar);EE=excess(er)
 X1,X2=rigid(X,a),rigid(X,b);linear=(1-w[:,None])*X1+w[:,None]*X2;dqs=dq(X,w,a,b);pinerr=float(N((linear-Y)[pin]).max()/s);assert pinerr<.0001,pinerr
 variants={'linear':linear,'linear-contact':contact(X,linear,w,b),'dq':dqs,'dq-contact':contact(X,dqs,w,b)}
 FF=np.array(at['outer']['faceIndices']);VF=np.array(at['visible']['faceIndices']);bad=FF[(ar[FF]<.5)|(ar[FF]>2)];target=np.unique(F[bad]);assert not pin[target].any()
 length=N(X[E[:,1]]-X[E[:,0]])/s;G=coo_matrix((np.r_[length,length],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X))).tocsr();dist=dijkstra(G,indices=target,min_only=True)
 cam=meta['camera'];Q=np.array(meta['pv']).reshape(4,4);Yp=proj(Y,Q,cam['w'],cam['h']);tv=np.unique(F[FF]);beforeExtent=float(Yp[tv,0].min());n0=area(Y,F)
 def eval(q,label):
  q=np.asarray(q,dtype=np.float32).astype(float);q[pin]=Y[pin];rr=areaR(q,F,A0);ee=edgeR(q,E,L);x=excess(rr);z=excess(ee);d=q-Y;dot=np.einsum('ij,ij->i',area(q,F),n0)
  nbad=int(((x>EA+1e-5)|(z[:0]>EE[:0])).sum()) if False else int((x>EA+1e-5).sum())
  out={'name':label,'areaBad':int((x>0).sum()),'edgeBad':int((z>0).sum()),'areaWorse':nbad,'edgeWorse':int((z>EE+1e-5).sum()),'invertedVsStock':int((dot<0).sum()),'outerAreaBad':int((x[FF]>0).sum()),'outerAreaExcess':float(x[FF].sum()),'outerAreaRatio':stats(rr[FF]),'visibleAreaBad':int((x[VF]>0).sum()),'targetExtentPx':float(proj(q,Q,cam['w'],cam['h'])[tv,0].min()-beforeExtent),'moved':int((N(d)>1e-9).sum()),'maxMm':float(N(d).max()/s),'fixedErrorMm':float(N(d[pin]).max()/s),'signedVolumeRelativeStock':volume(q,F)/volume(Y,F)}
  out['shapeNonWorse']=out['areaWorse']==0 and out['edgeWorse']==0 and out['invertedVsStock']==0
  return out,q
 baseline,unused=eval(Y,'stock');rec={'elev':e,'plane':53,'id':id,'sourceHashes':{k:r[k]['sha']for k in ['rest','positions','faces','weights']},'pinCount':int(pin.sum()),'pinRigidErrorMm':pinerr,'outerFaceCount':len(FF),'targetVertices':target.tolist(),'stock':baseline,'trials':[],'selected':None}
 best=None
 for name,V in variants.items():
  row,_=eval(V,name+'-global');rec['trials'].append(row)
  for rad in [4,8,12,20,32]:
   mask=1-smooth(dist/rad);mask[~np.isfinite(dist)]=0;mask[pin]=0
   for blend in [.05,.1,.2,.35,.5,.75,1.]:
    label=f'{name}-geo{rad}-blend{blend}';z,q=eval(Y+blend*mask[:,None]*(V-Y),label);rec['trials'].append(z)
    if z['shapeNonWorse'] and z['outerAreaExcess']<baseline['outerAreaExcess']-1e-7 and (best is None or z['outerAreaExcess']<best[0]['outerAreaExcess']):best=(z,q)
 if best is not None:
  z,q=best;path=O/f'{e}-shape-candidate.f32';path.write_bytes(q.astype('<f4').tobytes());z['candidateSha']=H(path.read_bytes());rec['selected']=z
 results.append(rec);print(e,'stock',baseline,'global',[(a['name'],a['outerAreaBad'],a['areaWorse'],a['edgeWorse'],a['targetExtentPx'])for a in rec['trials'] if 'global'in a['name']],'best',rec['selected'],flush=True)
(O/'screen.json').write_text(json.dumps({'scope':__doc__,'complete':True,'rows':results,'releaseReady':False},indent=2))

