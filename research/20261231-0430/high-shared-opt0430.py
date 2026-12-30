"""Optimize high-angle common analytic slab parameters with exact original
source weights/pins and unchanged 0.5–2 geometry limits. F64 integration
then Float32 whole source readback; rejected unless all independent gates."""
from pathlib import Path
import numpy as np,json,sys,time
from scipy.optimize import minimize
src=Path('work0430/high-shared0430.py').read_text();exec(compile(src[:src.index('rows=[];selected=[]')],'high shared source','exec'))
name=sys.argv[1];base=json.load(open(O/'high-shared0430.json'));best=min(base['final'],key=lambda q:q['loss']);start=np.r_[np.array(best['axis'][1:])/best['axis'][0],best['gamma'],best['epsilon'],best['dynamicMix'],[0.,0.,0.]]
bounds=[(-.6,.6),(-.6,.6),(-.5,1.5),(0,.35),(.25,.95),(-25,25),(-25,25),(-25,25)]
# 20-step full source metric search; all outcomes logged; selected final
# candidate is independently re-evaluated with 32 and 48 integration steps.
history=[];bestrow=None
def evaluate(q,steps=20,save=None):
 ax=N1(np.r_[1.,q[:2]])
 try:Y,gp=flow(X,ax,float(q[2]),float(q[3]),float(q[4]),q[5:],steps=steps);loss,rows=calc(Y,save)
 except ValueError:return {'params':q.tolist(),'loss':1e9,'bad':1e9,'failedGap':True}
 return {'params':q.tolist(),'axis':ax.tolist(),'gamma':float(q[2]),'epsilon':float(q[3]),'dynamicMix':float(q[4]),'gaugeShiftMm':q[5:].tolist(),'steps':steps,'gapMm':gp,'loss':loss,'bad':sum(r['edgeBad']+r['areaBad']for r in rows),'rows':rows}
def fun(q):
 global bestrow
 r=evaluate(np.array(q));history.append(r)
 if bestrow is None or (r['loss'],r['bad'])<(bestrow['loss'],bestrow['bad']):
  bestrow=r.copy();print('BEST',len(history),round(r['loss'],5),r['bad'],r['params'],flush=True);(O/f'high-opt-{name}0430.json').write_text(json.dumps({'scope':__doc__,'history':history,'best':bestrow,'releaseReady':False},indent=2))
 if len(history)%10==0:print('eval',len(history),round(r['loss'],4),r['bad'],flush=True)
 return r['loss']+.002*r['bad']
if name=='alt':start=np.array([.05,-.1,.65,.12,.70,0,0,0.])
opt=minimize(fun,start,bounds=bounds,method='Powell',options={'maxfev':130,'maxiter':10,'xtol':.006,'ftol':.0005});print('OPT',opt.message,len(history),flush=True)
q=np.array(bestrow['params']);final=[evaluate(q,32),evaluate(q,48,f'high-opt-{name}')];(O/f'high-opt-{name}0430.json').write_text(json.dumps({'scope':__doc__,'history':history,'best':bestrow,'final':final,'releaseReady':False},indent=2));print('FINAL',name,final[-1]['loss'],final[-1]['bad'],flush=True)
