"""Conservative continuous area reserve for two source faces. Exactly
fixed attachments and 80° join, no threshold changes. Native 320 interval
shape and changed-face independent self/bone checks still mandatory."""
import p90_native_guard90
from pec_chart2030 import *
O=P('recovery1226-1830/work/next90');p=O/'1830-p90-trap-80-90-sequential.npz';c=PecChart(p);X,F,C=c.X,c.F,c.C
faces={115574:(81.5,85.5),110701:(87.375,87.875)}
proof=J(P('recovery0100/work')/(p.stem+'-shape-volume.json'));assert proof['sourceSHA']==H(p) and {i for r in proof['rows'] for i in r['areaBad']}==set(faces) and not any(r['edgeBad'] or r['volume'][0]<.95 or r['volume'][1]>1.05 for r in proof['rows'])
for r in proof['rows']:
 for f in r['areaBad']:assert faces[f][0]<r['angles'][0]<r['angles'][1]<faces[f][1]
ids=np.unique(np.concatenate([F[f][C[F[f]]==0]for f in faces]));fi=np.flatnonzero(np.isin(F,ids).any(1));ff=F[fi];AA=N(np.cross(X[ff[:,1]]-X[ff[:,0]],X[ff[:,2]]-X[ff[:,0]]));Q=c.Q.copy();rows=[]
def sm(t):t=np.clip(t,0,1);return t*t*(3-2*t)
for k,st in enumerate(c.steps):
 e=st/32;q=c.world(int(st)).copy();initial=q.copy()
 for f0,(lo,hi) in faces.items():
  if not lo<e<hi:continue
  f=F[f0];v=q[f];u=v[1]-v[0];w=v[2]-v[0];cr=np.cross(u,w);A0=N(np.cross(X[f[1]]-X[f[0]],X[f[2]]-X[f[0]]));ratio=N(cr)/A0;weight=sm((e-lo)/.125)*sm((hi-e)/.125)
  goal=np.clip(ratio,.505,1.99);n=cr/max(N(cr),1e-20);g1=np.cross(w,n)/A0;g2=np.cross(n,u)/A0;G=np.stack([-g1-g2,g1,g2]);G[C[f]!=0]=0;den=(G*G).sum();assert den>0
  dx=(goal-ratio)*weight*G/den;q[f]+=dx
 q[ids]=((q[ids]*s).astype('<f4').astype(float)/s);Q[k,ids]=(q[ids]*s).astype('<f4');assert np.array_equal(q[C!=0],initial[C!=0])
 rat=N(np.cross(q[ff[:,1]]-q[ff[:,0]],q[ff[:,2]]-q[ff[:,0]]))/AA
 changed=N(q-initial).max();rows.append(dict(elev=e,maxMove=float(changed),min=float(rat.min()),max=float(rat.max()),bad=int(((rat<.5)|(rat>2)).sum())))
assert not any(r['bad'] for r in rows);assert np.array_equal(Q[c.A<=81.5],c.Q[c.A<=81.5])and np.array_equal(Q[c.A>=87.875],c.Q[c.A>=87.875])and np.array_equal(Q[:,C!=0],c.Q[:,C!=0]);changed=(Q.view('u4')!=c.Q.view('u4')).any((0,2));assert not changed[C!=0].any() and set(np.flatnonzero(changed))<=set(ids)
out=O/'1830-p90-trap-80-90-smallface.npz';np.savez_compressed(out,rest=X,sourceFaces=F,classes=C,anglesDeg=c.A,nodesWorldFloat32=Q);out.with_suffix('.json').write_text(json.dumps(dict(scope=__doc__,sourceSHA=H(p),shapeSourceSHA=H(P('recovery0100/work')/(p.stem+'-shape-volume.json')),candidateSHA=H(out),changedFaceIds=fi.tolist(),changedVertices=ids.tolist(),rows=rows,windows=faces),indent=2));print(H(out),len(fi),max(x['maxMove']for x in rows),flush=True)
