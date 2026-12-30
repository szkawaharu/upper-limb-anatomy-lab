"""Distinguish actual shape strain from F32 coordinate quantization on selected
135-degree analytic flow. Local-origin storage is a diagnostic, not changing
the renderer or claiming exact owner preservation after a new upload."""
from pathlib import Path
D=Path('work0330');src=(D/'opt-slab0330.py').read_text();exec(compile(src[:src.index('TRAJ={};rows=[]')],'opt slab functions','exec'))
TRAJ={};best=json.load(open(O/'opt-slab0330.json'))['best'];V,w=run(X,135,best['beta'],best['gamma'],best['epsilon'],12)
b=actual['135']['clavicle'];rigid=Rotation.from_quat(b['q']).apply(X[C==2]-np.array(b['rest'])/S)+np.array(b['p'])/S;V[C==1]=X[C==1];V[C==2]=rigid
p=(V*S).astype('<f4');assert H(p.tobytes())==best['sha'];Q=p.astype(float)/S
le=N(X[E[:,1]]-X[E[:,0]]);ar0=ar(X)
def metrics_detail(Z):
 e=N(Z[E[:,1]]-Z[E[:,0]])/le;a=ar(Z)/ar0;badE=np.flatnonzero((e<.5)|(e>2));badA=np.flatnonzero((a<.5)|(a>2));return {'metrics':metrics(Z),'badEdges':[{'id':int(i),'vertices':E[i].tolist(),'restLengthMm':float(le[i]),'ratio':float(e[i]),'owners':C[E[i]].tolist()}for i in badE],'badFaces':[{'id':int(i),'vertices':F[i].tolist(),'restArea2Mm2':float(ar0[i]),'ratio':float(a[i]),'owners':C[F[i]].tolist()}for i in badA]}
rows=[{'representation':'float64-analytic',**metrics_detail(V)},{'representation':'world-float32',**metrics_detail(Q)}]
for label,origin in [('sourceMean',X[np.unique(F)].mean(0)),('freeCenter',X[C==0].mean(0)),('bboxCenter',(X.min(0)+X.max(0))/2),('clavicleCenter',X[C==2].mean(0))]:
 local=((V-origin)*S).astype('<f4');Z=local.astype(float)/S+origin
 rows.append({'representation':'rebased-'+label,'originMm':origin.tolist(),'maxReconstructErrorMm':float(N(Z-V).max()),**metrics_detail(Z)})
for row in rows:print(row['representation'],row['metrics'],flush=True)
(O/'opt-precision0330.json').write_text(json.dumps({'scope':__doc__,'best':best,'rows':rows,'releaseReady':False},indent=2))
