"""Re-rank the 04:30 broad common high map using an explicit source-based
near-scapula movement gate, rather than optimizing shape while freezing
muscles. Then optimize analytic broad slab with soft movement loss.
No new owner masks, no clinical attachment claim."""
from pathlib import Path
import numpy as np,json,sys
from scipy.optimize import minimize
D0=Path('work0430/results');O0=Path('work0500/results');src=Path('work0430/high-shared0430.py').read_text();exec(compile(src[:src.index('rows=[];selected=[]')],'previous 5 muscle map','exec'))
P0=Path('work0430/results');O=Path('work0500/results');mt=json.load(open(O/'high-motion-audit0500.json'));ids=[];slices0=[];weights0=[];st=0
for k,x,w,region in zip(klist,xs,ws,regions):
 ii=np.array(mt['softSourceScapulaTargetIDs'][k],int);ids.extend((ii+region.start).tolist());weights0.extend(w[ii]);slices0.append(slice(st,st+len(ii)));st+=len(ii)
ids=np.array(ids,int);sx=X[ids];sw=np.array(weights0);rigid=Rotation.from_rotvec(om).apply(sx-c0)+c1;expect=(1-sw[:,None])*sx+sw[:,None]*rigid;expected=N(expect-sx)
def movement(Y):
 dy=N(Y-sx);rat=np.divide(dy,expected,out=np.zeros_like(dy),where=expected>.01);rows=[];loss=0.;stationary=0
 for k,s in zip(klist,slices0):
  p=rat[s];q=dy[s];e=expected[s];# penalize all deficient soft movement, not only median
  l=float(np.mean(np.maximum(.55-p,0)**2)+.15*np.mean(np.maximum(p-1.8,0)**2));loss+=l;stationary+=int((q<.01).sum());rows.append({'muscle':k,'sourceNearCount':len(p),'moving':int((q>.01).sum()),'ratioMedian':float(np.median(p)),'ratioP10':float(np.quantile(p,.1)),'softDeficitLoss':l,'medianTargetErrorMm':float(np.median(N(Y[s]-expect[s])))})
 return {'movementLoss':loss,'stationary':stationary,'rows':rows,'medianFloorPass':all(r['ratioMedian']>=.55 for r in rows),'movementPass':stationary==0 and all(r['ratioMedian']>=.55 for r in rows)}
j=json.load(open(P0/'high-shared0430.json'));screen=[]
for r in j['rows']:
 try:Y,gg=flow(sx,np.array(r['axis']),r['gamma'],r['epsilon'],r['dynamicMix'],steps=24)
 except ValueError:continue
 m=movement(Y);screen.append({**{k:r[k]for k in ('name','axis','gamma','epsilon','dynamicMix','loss','bad')},**m})
best=sorted(screen,key=lambda q:(not q['movementPass'],q['movementLoss']>.025,q['loss']))[:8]
for q in best:print('RERANK',q['name'],q['bad'],round(q['loss'],2),q['movementPass'],q['stationary'],round(q['movementLoss'],4),[round(r['ratioMedian'],2)for r in q['rows']],flush=True)
(O/'high-map-movement-screen0500.json').write_text(json.dumps({'scope':__doc__,'screen':screen,'best':best,'releaseReady':False},indent=2))
if len(sys.argv)>1 and sys.argv[1]=='screen':raise SystemExit
name=sys.argv[1]if len(sys.argv)>1 else 'main';r=best[0]if name=='main'else best[min(3,len(best)-1)];axis=np.array(r['axis']);start=np.r_[axis[1:]/max(.1,axis[0]),r['gamma'],r['epsilon'],r['dynamicMix'],[0,0,0]]
bounds=[(-1.5,1.5),(-1.5,1.5),(-1,1.8),(0,.35),(0,.85),(-40,40),(-40,40),(-40,40)];start=np.clip(start,[q[0]for q in bounds],[q[1]for q in bounds])
history=[];chosen=None
def ev(q,n=20,save=None):
 ax=N1(np.r_[1.,q[:2]])
 try:Y,gp=flow(X,ax,float(q[2]),float(q[3]),float(q[4]),q[5:],steps=n);ls,rr=calc(Y,save);mm=movement(Y[ids])
 except ValueError:return {'params':q.tolist(),'loss':1e9,'bad':1e9,'movementLoss':1e9,'stationary':99999,'movementPass':False}
 return {'params':q.tolist(),'axis':ax.tolist(),'steps':n,'gamma':float(q[2]),'epsilon':float(q[3]),'dynamicMix':float(q[4]),'gaugeShiftMm':q[5:].tolist(),'gapMm':gp,'loss':ls,'bad':sum(z['edgeBad']+z['areaBad']for z in rr),'shapeRows':rr,**mm}
def fun(q):
 global chosen
 r=ev(np.array(q));history.append(r)
 if chosen is None or (not r['movementPass'],r['movementLoss']>.025,r['loss'])<(not chosen['movementPass'],chosen['movementLoss']>.025,chosen['loss']):
  chosen=r.copy();print('BEST',len(history),r['bad'],round(r['loss'],3),r['movementPass'],r['stationary'],round(r['movementLoss'],4),r['params'],flush=True);(O/f'high-map-moveopt-{name}0500.json').write_text(json.dumps({'scope':__doc__,'history':history,'best':chosen,'releaseReady':False},indent=2))
 if len(history)%15==0:print('EVAL',len(history),r['bad'],r['stationary'],round(r['movementLoss'],3),flush=True)
 # movement loss per muscle scale; protect against a shape-only frozen
 # solution. penalize fractional nonmoving points but not use as acceptance.
 return r['loss']+6000*r['movementLoss']+30*r['stationary']+.002*r['bad']
opt=minimize(fun,start,method='Powell',bounds=bounds,options={'maxfev':100,'maxiter':8,'xtol':.006,'ftol':.0005});print('OPT',opt.message,len(history),flush=True)
q=np.array(chosen['params']);tag=f'high-moveopt-{name}';final=[ev(q,32),ev(q,48,tag)]
(O/f'high-map-moveopt-{name}0500.json').write_text(json.dumps({'scope':__doc__,'history':history,'best':chosen,'final':final,'releaseReady':False},indent=2));print('FINAL',tag,final[-1]['bad'],final[-1]['loss'],final[-1]['stationary'],final[-1]['movementPass'],flush=True)
