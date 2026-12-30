"""High-angle common field: distinguish local continuous source tangent
stretch/area from coarse triangle chord defects at every failing source
triangle or edge. Exact original source weights/pins unchanged. Numeric
finite differences, not clinical material or actual-angle proof."""
from pathlib import Path
import numpy as np,json
D=Path('work0430/results');O=Path('work0500/results');src=Path('work0430/high-shared0430.py').read_text();exec(compile(src[:src.index('rows=[];selected=[]')],'high source map','exec'))
D=Path('work0430/results');O=Path('work0500/results');q=next(q for q in json.load(open(D/'high-shared0430.json'))['final']if q['name']=='high-x-0-0.25-0.5');ax=np.array(q['axis']);params=(ax,q['gamma'],q['epsilon'],q['dynamicMix']);samples=[];desc=[];N=lambda x:np.linalg.norm(x,axis=-1)
for k,x,f,e,l,a in zip(klist,xs,fs,es,ll,aa):
 y=np.fromfile(D/f'{k}-{q["name"]}-135.f32','<f4').reshape(-1,3).astype(float)/S;er=N(y[e[:,1]]-y[e[:,0]])/l;ar=N(np.cross(y[f[:,1]]-y[f[:,0]],y[f[:,2]]-y[f[:,0]]))/a
 for i in np.flatnonzero((er<.5)|(er>2)):
  A=x[e[i]];u=(A[1]-A[0])/l[i];forbidden=np.linspace(0,1,5)
  for t in forbidden:samples.append(A[0]+t*(A[1]-A[0]));desc.append((k,'edge',int(i),float(er[i]),u.tolist(),None))
 for i in np.flatnonzero((ar<.5)|(ar>2)):
  A=x[f[i]];u=A[1]-A[0];u/=N(u);v=A[2]-A[0];v-=np.dot(v,u)*u;v/=N(v)
  for b in ([1,0,0],[0,1,0],[0,0,1],[.5,.5,0],[.5,0,.5],[0,.5,.5],[1/3]*3):samples.append(np.array(b)@A);desc.append((k,'area',int(i),float(ar[i]),u.tolist(),v.tolist()))
p=np.array(samples);jac=[];step=.002
for i in range(3):
 delta=np.zeros(3);delta[i]=step;y1=flow(p+delta,*params,steps=48)[0];y0=flow(p-delta,*params,steps=48)[0];jac.append((y1-y0)/(2*step))
J=np.stack(jac,axis=-1);det=np.linalg.det(J);rows={}
for i,(k,t,f,r,u,v)in enumerate(desc):
 key=(k,t,f);val=N(J[i]@np.array(u))if t=='edge'else N(np.cross(J[i]@np.array(u),J[i]@np.array(v)))
 o=rows.setdefault(key,{'muscle':k,'kind':t,'id':f,'chordRatio':r,'localRatios':[],'localDeterminants':[]});o['localRatios'].append(float(val));o['localDeterminants'].append(float(det[i]))
summary=[]
for k in ('v59TrapMiddle','v59TrapLower'):
 for t in ('edge','area'):
  rr=[q for q in rows.values()if q['muscle']==k and q['kind']==t];chordOnly=[q for q in rr if min(q['localRatios'])>=.5 and max(q['localRatios'])<=2];q={'muscle':k,'kind':t,'failedChords':len(rr),'allLocalSamplesWithinBand':len(chordOnly),'atLeastOneLocalFail':len(rr)-len(chordOnly),'localRange':[min(min(r['localRatios'])for r in rr),max(max(r['localRatios'])for r in rr)]if rr else []};summary.append(q);print(q,flush=True)
res={'scope':__doc__,'pointCount':len(p),'detRange':[float(det.min()),float(det.max())],'summary':summary,'rows':list(rows.values()),'releaseReady':False};(O/'high-jac-diagnosis0500.json').write_text(json.dumps(res,indent=2))
