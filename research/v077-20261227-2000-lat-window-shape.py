"""Conservative sampled neighborhood continuation of the static lat shape
candidate. Exact stock p90 native 1/32 degree samples; C2 window for free-only
displacement, original stock endpoints and fixed vertices bit exact.
This is not continuous geometric certification."""
from pathlib import Path as P
import numpy as np,json,hashlib,time
W=P('recovery1227-2000/work');D=P('recovery1227-1800/work/dynamic-p90-lat-state1800');p=P('recovery1227-1930/work/1930-lat-selflocked-3.f32')
H=lambda b:hashlib.sha256(b).hexdigest();rec=json.load((D/'lat-state.json').open());man=json.load((W/'2000-lat-stock-near815-samples.json').open())
def read(f,k,t,sh):
 b=f.read_bytes();assert H(b)==k;return np.frombuffer(b,t).reshape(sh).copy()
X=read(D/rec['files']['rest']['name'],rec['files']['rest']['SHA'],'<f4',(-1,3)).astype(float)
F=read(D/rec['files']['faces']['name'],rec['files']['faces']['SHA'],'<u4',(-1,3)).astype(int)
w=read(D/rec['files']['weights']['name'],rec['files']['weights']['SHA'],'<f4',(-1,))
fixed=(w==0)|(w==1);n=len(w);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
N=lambda x:np.linalg.norm(x,axis=-1);L0=N(X[E[:,1]]-X[E[:,0]]);E=E[L0>=.5*.00555];L=L0[L0>=.5*.00555]
A=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));assert np.all(A>0)
def ratios(q):
 ar=N(np.cross(q[F[:,1]]-q[F[:,0]],q[F[:,2]]-q[F[:,0]]))/A
 er=N(q[E[:,1]]-q[E[:,0]])/L
 return ar,er
stock={}
for r in man['rows']:
 e=r['angle']
 if 80.5<=e<=82.5:
  q=read(W/r['file'],r['sha'],'<f4',(-1,3)).astype(float);a,b=ratios(q);stock[e]=(q,a,b)
q0=stock[81.5][0];cand=read(p,'35a14e5dff51b1080b7ec08a7f51e7735deaa5b0b777093c9ea2e4157825a0f5','<f4',(-1,3)).astype(float);delta=cand-q0;assert np.array_equal(delta[fixed],np.zeros_like(delta[fixed]));assert np.count_nonzero((delta!=0).any(1))==2891
df=lambda v:np.maximum(.5-v,0)+np.maximum(v-2,0)
base={e:(df(a),df(b),(a<.5)|(a>2),(b<.5)|(b>2))for e,(q,a,b)in stock.items()}
for d in [base[x] for x in base]:assert np.isfinite(d[0]).all()and np.isfinite(d[1]).all()
def bump(e,r):
 t=min(1,abs(e-81.5)/r);return 1-t**3*(10-15*t+6*t*t)
def eval_one(e,d,r):
 q,a,b=stock[e];g=bump(e,r);c=(q+g*d).astype('<f4').astype(float);assert np.array_equal(c[fixed],q[fixed]);ar,er=ratios(c);x,y,fa,fb=base[e];u,v=df(ar),df(er);bf=(ar<.5)|(ar>2);be=(er<.5)|(er>2)
 badf=np.flatnonzero((u>x+1e-5)|(bf&~fa));bade=np.flatnonzero((v>y+1e-5)|(be&~fb))
 return c,badf,bade,dict(angle=e,gain=g,oldArea=int(fa.sum()),newArea=int(bf.sum()),oldEdge=int(fb.sum()),newEdge=int(be.sum()),newOrWorseArea=len(badf),newOrWorseEdge=len(bade),changed=int((c!=q).any(1).sum()))
results=[]
for radius in [.5,1.0]:
 d=delta.copy();angles=sorted(e for e in stock if abs(e-81.5)<=radius);history=[]
 for it in range(16):
  locks=[];rows=[]
  for e in angles:
   c,bf,be,row=eval_one(e,d,radius);locks += [F[bf].ravel(),E[be].ravel()];rows.append(row)
  ix=np.unique(np.concatenate(locks));ix=ix[(d[ix]!=0).any(1)];history.append(dict(it=it,locked=len(ix),retained=int((d!=0).any(1).sum()),badArea=sum(r['newOrWorseArea']for r in rows),badEdge=sum(r['newOrWorseEdge']for r in rows)))
  print(radius,history[-1],flush=True)
  if not len(ix):break
  d[ix]=0
 rows=[];hashes={}
 for e in angles:
  c,bf,be,row=eval_one(e,d,radius);rows.append(row);b=c.astype('<f4').tobytes();fn=f'2000-lat-window{radius}-{e}.f32';(W/fn).write_bytes(b);hashes[str(e)]={'file':fn,'sha':H(b)}
 dd=d.astype('<f8').tobytes();(W/f'2000-lat-window{radius}-delta.f64').write_bytes(dd)
 cen=next(x for x in rows if x['angle']==81.5);r=dict(radius=radius,interval=[angles[0],angles[-1]],samples=len(angles),history=history,center=cen,rows=rows,poseAssets=hashes,deltaSHA=H(dd),allSampledShapeNonworsening=all(not(r['newOrWorseArea']or r['newOrWorseEdge'])for r in rows),sourceExactEndpoints=rows[0]['changed']==rows[-1]['changed']==0,releaseReady=False);results.append(r)
 (W/'2000-lat-sampled-window-shape-result.json').write_text(json.dumps(dict(scope=__doc__,sourceDeltaSHA=H(p.read_bytes()),results=results,releaseReady=False),indent=2))
 print('RESULT',radius,cen,flush=True)
