"""Independent nearest-neighbor native pose correction to the accepted
81.5-degree static candidate. Original pin/stock relative guard exact.
Not a continuous interpolation proof."""
from pathlib import Path as P
import sys,json,hashlib,numpy as np,time
sys.argv=['temporal_local2230.py','2','ring2-micro','1.5']
src=P('recovery1227-2230/work/full_lp_ipm2230.py').read_text();exec(compile(src[:src.index('from scipy.optimize import linprog')],'stock guard','exec'))
from scipy.optimize import linprog
Qcenter=Q.copy();Bcenter=np.fromfile(W/'iterative-pass-11.f32','<f4').reshape(-1,3).astype(float)/s;delta0=Bcenter-Qcenter
T=W/'temporal-stock';r=J(T/'receipt.json');assert r['allPassed'];out=[]
for angle in [81.46875,81.53125]:
 x=next(z for z in r['poses']if z['angle']==angle);p=T/x['file']['name'];assert H(p.read_bytes())==x['file']['sha'];Q=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/s
 for k,b in bones.items():
  rig=x['bones'][k];b.rot=Rotation.from_quat(rig['q']);b.p=np.array(rig['p'])/s;b.rest=np.array(rig['rest'])/s
 oldA2=areas(Q)[fia];oldE2=lengths(Q)[eia];base=sample(Q);baseD={k:np.maximum(-b.signed(base),0)-srcD[k]for k,b in bones.items()};near={k:np.flatnonzero(mov&(b.signed(base,margin=maxmove+.2)+srcD[k]+np.maximum(.1,baseD[k])<maxmove+.3))for k,b in bones.items()}
 dsrc=P('recovery1227-2230/work/discrete_micro2230.py').read_text();a=dsrc.index('oldvi=vi.copy()');b=dsrc.index('out=[]',a);exec(compile(dsrc[a:b],'discrete repair setup','exec'))
 isrc=P('recovery1227-2230/work/iterative_refine2230.py').read_text();a=isrc.index('def repair(');b=isrc.index("B=np.fromfile(W/'discrete",a);exec(compile(isrc[a:b],'exact microrepair','exec'))
 t=abs(angle-81.5);gain=1-t**3*(t*(6*t-15)+10);target=(gain*delta0[vi]).ravel();initial,_=check(qr(target),str(angle)+'-initial');print('initial',initial,flush=True);best=None
 for cap2 in [.025,.075]:
  v,j=guard(target);scale0=np.maximum(np.abs(j).max(1),1e-8);keep=(np.abs(j).max(1)>1e-12)&(v/scale0<2*cap2*np.sum(np.abs(j)/scale0[:,None],1)+.0001);scale=scale0[keep]
  st=time.time();last=target.copy();it=[0];cache={}
  def get(z):
   if 'z'not in cache or not np.array_equal(z,cache['z']):
    cache['z']=z.copy();vv,jj=guard(z);cache['v']=vv[keep]/scale;cache['j']=jj[keep]/scale[:,None]
   return cache['v'],cache['j']
  def ob(z):
   d=z-target;return np.dot(d,d),2*d
  def cb(z):
   last[:]=z;it[0]+=1
   if it[0]%10==0:print('iter',angle,cap2,it[0],ob(z)[0],get(z)[0].min(),time.time()-st,flush=True)
   if time.time()-st>35:raise TimeoutError
  try:sol=minimize(ob,target,jac=True,method='SLSQP',constraints=[{'type':'ineq','fun':lambda z:get(z)[0],'jac':lambda z:get(z)[1]}],bounds=[(x-cap2,x+cap2)for x in target],callback=cb,options={'maxiter':120,'ftol':1e-12});z=sol.x;status=str(sol.message)
  except TimeoutError:z=last;status='35s limit'
  Y,steps=repair(qr(z),25);rec,_=check(Y,str(angle)+'-'+str(cap2));rec.update(angle=angle,cap=cap2,solverStatus=status,iterations=it[0],boundMin=float(get(z)[0].min()),repairSteps=steps,maxDeltaFromEnvelopeMm=float(N(Y-qr(target)).max()),elapsed=time.time()-st)
  raw=(Y*s).astype('<f4').tobytes();fn=W/f'temporal-local-{angle}-{cap2}.f32';fn.write_bytes(raw);rec.update(file=fn.name,sha=H(raw));out.append(rec);print('RESULT',rec,flush=True)
  (W/'2230-temporal-local-result.json').write_text(json.dumps(dict(scope=__doc__,rows=out,releaseReady=False),indent=2))
  if rec['passing']:break
print('COMPLETE',flush=True)
