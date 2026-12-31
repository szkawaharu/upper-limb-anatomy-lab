"""Contact-aware coupled fixed chart with *adaptive* separation axes.
The earlier proposal system had 176 fixed-coordinate contradictory witness
rows and 49 opposite proposals for the same source parent pair. Recompute
triangle SAT alternatives from current diagnostic geometry, choose a
separating axis each outer step, hold it for a short optimization. Exact
independent pin, material, geometry and contact verification remains required.
"""
import importlib.util
from pathlib import Path
import numpy as np,json,time,sys,os
from scipy.optimize import minimize
s=importlib.util.spec_from_file_location('joint',Path(__file__).with_name('coupled-contact1030.py'));m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
prior=m.axis.copy()
tspec=importlib.util.spec_from_file_location('tangent',Path(__file__).with_name('tangent-step1030.py'));tm=importlib.util.module_from_spec(tspec);tspec.loader.exec_module(tm)
LP=os.environ.get('TANGENT_STEP','0')=='1'

fspec=importlib.util.spec_from_file_location('fullbox',Path(__file__).with_name('fresh-fullbox1030.py'));fb=importlib.util.module_from_spec(fspec);fspec.loader.exec_module(fb)

bs=importlib.util.spec_from_file_location('bones',Path(__file__).with_name('refresh-bone-planes1030.py'));bm=importlib.util.module_from_spec(bs);bs.loader.exec_module(bm);bone=bm.DynamicBones(m)

gspec=importlib.util.spec_from_file_location('guide',Path(__file__).with_name('guide-objective1030.py'));gm0=importlib.util.module_from_spec(gspec);gspec.loader.exec_module(gm0)
gweight=float(os.environ.get('SHAPE_GUIDE_WEIGHT','0'))
guides={c:gm0.Guide(m,ch) for c,ch in m.charts.items()} if gweight>0 else {}
vspec=importlib.util.spec_from_file_location('visibleGuide',Path(__file__).with_name('visible-guide-objective1030.py'));vgm=importlib.util.module_from_spec(vspec);vspec.loader.exec_module(vgm)
vweight=float(os.environ.get('VISIBLE_GUIDE_WEIGHT','0'));visibleGuides={c:vgm.VisibleGuide(m,ch) for c,ch in m.charts.items()} if vweight>0 else {}
guards={}
if m.mode=='slide':
 sp=importlib.util.spec_from_file_location('guard',Path(__file__).with_name('sliding-coupled-patch1030.py'));gm=importlib.util.module_from_spec(sp);sp.loader.exec_module(gm)
 guards={c:gm.Guard(m,c,m.charts[c],r) for c,r in [(7,20),(8,40)]}

def positions(Y):
 W=m.Xw.copy()
 for c,ch in m.charts.items():
  s,j,w,_,_,_=m.maps[c];W[s]=np.einsum('ij,ijk->ik',w,Y[c][j])
 return W
def choose(Y,margin):
 W=positions(Y);A=W[m.pair[:,0]];B=W[m.pair[:,1]]
 E=A[:,[1,2,0]]-A;G=B[:,[1,2,0]]-B;N=np.cross(E[:,0],E[:,1]);M=np.cross(G[:,0],G[:,1])
 cross=np.cross(E[:,:,None,:],G[:,None,:,:]).reshape(-1,9,3)
 # Triangle normals, 9 cross-edge axes, both in-plane edge normals,
 # and prior witness as a fallback. This is a local diagnostic heuristic.
 axes=np.concatenate([N[:,None,:],M[:,None,:],cross,np.cross(N[:,None,:],E),np.cross(M[:,None,:],G),prior[:,None,:]],axis=1)
 norm=np.linalg.norm(axes,axis=-1);ok=norm>1e-10;axes/=np.maximum(norm[:,:,None],1e-10)
 Ap=np.einsum('ivd,iad->iva',A,axes);Bp=np.einsum('ivd,iad->iva',B,axes);d0=Ap.max(1)-Bp.min(1);d1=Bp.max(1)-Ap.min(1)
 d0[~ok]=np.inf;d1[~ok]=np.inf;d=np.concatenate([d0,d1],1);k=d.argmin(1);r=np.arange(len(k));i=k%axes.shape[1];v=axes[r,i];v[k>=axes.shape[1]]*=-1
 return v,np.maximum(d[r,k]+margin,0)
def met(Y,margin):
 a,gap=choose(Y,margin);old=m.axis;m.axis=a
 out=m.metrics(Y);m.axis=old
 out['adaptiveMinAxisDeficits']=int((gap>margin).sum());out['adaptiveMinAxisSeverity']=float(np.dot(gap,gap));out['adaptiveMaxGapMm']=float(gap.max())
 out.update(bone.refresh(Y,False))
 out['visibleGuide']={str(c):v.measure(Y[c]) for c,v in visibleGuides.items()}
 out['visibleGuideSquared']=sum(v['squared'] for v in out['visibleGuide'].values())
 out['visibleGuideRMSMm']=float(np.sqrt(out['visibleGuideSquared']/sum(v['samples'] for v in out['visibleGuide'].values()))) if visibleGuides else None
 out['stockGuide']={str(c):v.measure(Y[c]) for c,v in guides.items()}
 out['stockGuideSumSquared']=sum(v['squared'] for v in out['stockGuide'].values())
 out['stockGuideRMSMm']=float(np.sqrt(out['stockGuideSumSquared']/sum(v['area'] for v in out['stockGuide'].values()))) if guides else None
 out['slidingGuards']={str(c):guard.measure(Y[c]) for c,guard in guards.items()}
 out['slidingFailures']=sum(q['patchGapCount']+q['signedDepthCount'] for q in out['slidingGuards'].values())
 out['slidingSeverity']=sum(q['severity'] for q in out['slidingGuards'].values())
 return out
def run(weight,stages,steps):
 x=m.flatten({c:ch.Y0 for c,ch in m.charts.items()});Y=m.split(x);t0=time.time();margin=.02;initial=met(Y,margin);best=initial;bestY=Y;history=[{'stage':-1,**initial}];h=m.h;reg=1e-4;cw=bw=weight
 def score(q):return(q['negativeDet'],int(q['materialBad']>0),q['materialSeverity'] if q['materialBad'] else 0.,int(q['slidingFailures']>0),q['slidingSeverity'] if q['slidingFailures'] else 0.,q['adaptiveMinAxisSeverity']+q['actualWitnessDepthSeverity']+gweight*q['stockGuideSumSquared']/(m.h*m.h)+vweight*q['visibleGuideSquared'])
 def obj(x):
  Y=m.split(x);res={c:ch.material(Y[c],reg)for c,ch in m.charts.items()};fun=sum(v[0]for v in res.values());G={c:v[1]for c,v in res.items()}
  gap,d,i0,i1=m.constraints(Y);fun+=(cw*np.dot(gap,gap)+bw*np.dot(d,d))/(h*h)
  k=np.arange(len(m.pair));v0=m.pair[k,0,i0];v1=m.pair[k,1,i1];grad=2*cw*gap[:,None]*m.axis/(h*h);Wgrad=np.stack([np.bincount(v0,weights=grad[:,j],minlength=len(m.u))-np.bincount(v1,weights=grad[:,j],minlength=len(m.u))for j in range(3)],1);pg=-2*bw*d[:,None]*m.pn/(h*h)
  for c,ch in m.charts.items():
   s,j,w,t,pj,pw=m.maps[c];G[c]+=ch.scatter(j,w,Wgrad[s])+ch.scatter(pj,pw,pg[t])
   if c in guards:
    f0,g0=guards[c].objective(Y[c],10.);fun+=f0;G[c]+=g0
   if c in guides:
    f1,g1=guides[c].objective(Y[c],gweight);fun+=f1;G[c]+=g1
   if c in visibleGuides:
    f1,g1=visibleGuides[c].objective(Y[c],vweight);fun+=f1;G[c]+=g1
   G[c]=ch.gradproject(G[c])
  return float(fun),m.flatten(G)
 # Independent fresh per-chart material solve, so a single inverted
 # component cannot be masked by a larger neighboring domain. Then contact
 # optimization stages backtrack to retain exact numerical material/guard
 # gates. A diagnostic iterate is not an accepted pose.
 fields={}
 for c,ch in m.charts.items():
  y=(guides[c].seed() if c in guides and os.environ.get('STOCK_SEED','0')=='1' else (fb.seed(m,ch) if m.mode=='fixed' and c==7 else ch.Y0)).ravel();found=None;bestlocal=None
  for phase in range(3):
   lam=1e-4*(.05**phase)
   def ownobj(x):
    Y=ch.project(x.reshape(-1,3));f,G=ch.material(Y,lam)
    if c in guards:
     f0,g0=guards[c].objective(Y,10.*(3**phase));f+=f0;G+=g0
    if c in guides and os.environ.get('STOCK_SEED','0')=='1':
     f1,g1=guides[c].objective(Y,gweight*(.1**(phase+1)));f+=f1;G+=g1
    return f,ch.gradproject(G).ravel()
   def check(v):
    Y=ch.project(v.reshape(-1,3));a=m.mat.metrics(m.g.J(Y,ch.ia,ch.ib,h),ch.surf);b=guards[c].measure(Y) if c in guards else {'patchGapCount':0,'signedDepthCount':0,'severity':0.}
    return Y,a,b
   class LocalDone(Exception):pass
   localIt=0
   def lcb(x):
    nonlocal localIt,found,bestlocal
    localIt+=1
    if localIt%5:return
    Y,a,b=check(x);scorelocal=(a['negativeDetTets'],a['badTets'],a['sumViolationSquared'],b['patchGapCount']+b['signedDepthCount'],b['severity'])
    if bestlocal is None or scorelocal<bestlocal[0]:bestlocal=(scorelocal,Y)
    if not a['badTets'] and not (b['patchGapCount']+b['signedDepthCount']):found=Y;raise LocalDone
   Y,a,b=check(y)
   if not a['badTets'] and not (b['patchGapCount']+b['signedDepthCount']):found=Y;bestlocal=((0,0,0,0,b['severity']),Y);break
   try:res=minimize(ownobj,y,jac=True,method='L-BFGS-B',callback=lcb,options={'maxiter':700,'maxls':30,'ftol':1e-12,'gtol':1e-7,'maxcor':10});y=res.x;Y,a,b=check(y)
   except LocalDone:break
   scorelocal=(a['negativeDetTets'],a['badTets'],a['sumViolationSquared'],b['patchGapCount']+b['signedDepthCount'],b['severity'])
   if bestlocal is None or scorelocal<bestlocal[0]:bestlocal=(scorelocal,Y)
   if not a['badTets'] and not (b['patchGapCount']+b['signedDepthCount']):found=Y;break
  fields[c]=found if found is not None else bestlocal[1]
  print(weight,'fresh-component',c,'phase',phase,'score',bestlocal[0],flush=True)
 x=m.flatten(fields);Y=m.split(x);q=met(Y,margin);history.append({'stage':'independent-material-init',**q})
 if score(q)<score(best):best=q;bestY=Y
 print(weight,'independent-material-init',{k:v for k,v in q.items()if k!='groups'},flush=True)
 for stage in range(stages):
  Y=m.split(x);m.axis=choose(Y,margin)[0];bone.refresh(Y,True)
  # Anneal penalty to seek original material feasibility, not relax any gates.
  cw=bw=weight*(.1**(stage//max(1,stages//3)));reg=1e-4*(.5**(stage//max(1,stages//3)))
  previous=met(m.split(x),margin);stepMeta=None
  if LP and not previous['materialBad'] and not previous['slidingFailures']:
   _,grad=obj(x);gg={c:grad.reshape(-1,3)[m.offset[i]:m.offset[i+1]] for i,c in enumerate(m.charts)}
   d,stepMeta=tm.lp_direction(m,m.split(x),gg,guards,.25)
   if d is None:d=np.zeros_like(x)
   class Step:pass
   r=Step();r.x=x+d
  else:r=minimize(obj,x,jac=True,method='L-BFGS-B',options={'maxiter':steps,'maxls':30,'ftol':1e-12,'gtol':1e-7,'maxcor':10})
  proposal=r.x;trial=met(m.split(proposal),margin)
  alpha=1.
  if not previous['materialBad'] and not previous['slidingFailures']:
   # Preserve material, signed-depth and patch acceptance in the solver's
   # best diagnostic iterate. The exact final audit remains independent.
   while (trial['materialBad'] or trial['slidingFailures'] or score(trial)>score(previous)) and alpha>1/256:
    alpha*=.5;proposal=x+alpha*(r.x-x);trial=met(m.split(proposal),margin)
   if trial['materialBad'] or trial['slidingFailures'] or score(trial)>score(previous):alpha=0.;proposal=x;trial=previous
  x=proposal;Y=m.split(x);q=trial;history.append({'stage':stage,'acceptedLineStep':alpha,'linearizedStep':stepMeta,**q})
  if score(q)<score(best):best=q;bestY=Y
  print(weight,stage,{k:v for k,v in q.items()if k!='groups'},flush=True)
 label=f'visible13-{m.mode}-w{weight:g}-g{gweight:g}-v{vweight:g}';files=[];combined=m.g.X0.copy()
 for c,ch in m.charts.items():
  Y=bestY[c];index,w=m.g.weights(m.g.X[ch.ix],ch.lo,ch.n,h);pos=(np.einsum('ij,ijk->ik',w,Y[index])*m.g.S).astype('<f4');want=(ch.Ypin*m.g.S).astype('<f4');q0=pos[np.searchsorted(ch.ix,ch.pin)];assert np.array_equal(q0,want);combined[ch.ix]=pos
  fp=m.O/f'{label}-g{c}.npz';np.savez_compressed(fp,lo=ch.lo,n=ch.n,step=h,field=Y,sourceIndices=ch.ix,position=pos,retained=ch.occ,boundary=ch.surface);files.append({'group':c,'file':fp.name,'sha':m.g.H(fp.read_bytes()),'fieldSHA':m.g.H(Y.tobytes()),'pinF32Exact':True})
 combined.tofile(m.O/f'{label}.f32');rep={'scope':__doc__,'mode':m.mode,'angle':90,'weight':weight,'stockGuideWeight':gweight,'visibleGuideWeight':vweight,'stockSeed':os.environ.get('STOCK_SEED','0')=='1','linearizedTrustStep':LP,'slidingInnerReserveTighteningMm':next(iter(guards.values())).tighten if guards else 0.,'initial':initial,'best':best,'history':history,'files':files,'combinedSHA':m.g.H(combined.tobytes()),'seconds':time.time()-t0,'releaseReady':False};(m.O/f'{label}.json').write_text(json.dumps(rep,indent=2));print('DONE',label,rep['seconds'],flush=True)
if __name__=='__main__':run(float(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
