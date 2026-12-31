"""Conservative residual fit from material-valid provisional contact
chart. Source contacts remain a separate hypothesis, not owners added
to the actual model. Original pins fixed. No geometry gate relaxed."""
from pathlib import Path
import sys
seed=sys.argv[1];thr=float(sys.argv[2]);sys.argv=[sys.argv[0],sys.argv[3]]
s=Path('research/20270101-0200/lower-source-contact-hypothesis0200.py').read_text();exec(compile(s[:s.index('out=[]')],'base','exec'))
z=np.load(D/(seed+'.npz'));assert (z['lo']==lo).all()and(z['n']==n).all()
hyp=np.flatnonzero(abs(d)<=thr);fixed1=np.unique(j[hyp][ww[hyp]>0]);assert np.array_equal(fixed1,z['hypothesisNodes'])and np.array_equal(hyp,z['hypothesisPins']);fix=np.union1d(fixed0,fixed1);free=np.setdiff1d(np.arange(N),fix);Y=z['field'].copy();known=Y[fix].copy();assert np.array_equal(Y[fixed0],node[fixed0])
def valid(q):
 return not(q['badTets']or q['monoBad']) and q['minSingular']>=.50001 and q['minDet']>=.50001 and q['minPlaneArea']>=.50001 and q['maxSingular']<=1.99999 and q['maxDet']<=1.99999 and q['maxPlaneArea']<=1.99999
def maxstep(Y,d):
 A=J(Y,ia,ib,h);B=J(d,ia,ib,h)
 if valid(evalJ(A+B)):return 1.
 a,b=0.,1.
 for _ in range(18):
  m=(a+b)/2
  if valid(evalJ(A+m*B)):a=m
  else:b=m
 return a*.999
results=[]
for turn in range(3):
 baseline=report(Y);best=(baseline['fitRMSMm'],Y,baseline);res=Yt-W@Y;rh=W.T@(mass[:,None]*res)
 for eta,lam in [(0.,.05),(.1,.25),(1.,.25),(4.,.25),(16.,.25),(64.,.25),(1.,1.),(4.,1.),(16.,1.),(64.,1.)]:
  A=K+eta*K2+lam*L+diags(np.full(N,1e-7));fac=splu(A[free][:,free].tocsc());dd=np.zeros_like(node);dd[free]=fac.solve(lam*rh[free]);alpha=maxstep(Y,dd);Y1=Y+alpha*dd;assert np.array_equal(Y1[fix],known);q=report(Y1);assert valid(q);q.update(turn=turn,eta=eta,lam=lam,alpha=alpha);results.append(q)
  if q['fitRMSMm']<best[0]:best=(q['fitRMSMm'],Y1,q)
 print(turn,baseline['fitRMSMm'],best[0],best[2].get('alpha'),flush=True);Y=best[1]
 if baseline['fitRMSMm']-best[0]<1e-4:break
name=seed.replace('0200','-residual0200');f=D/(name+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=Y,referenceRotation=T,pinTrunk=fixed0,hypothesisPins=hyp,hypothesisNodes=fixed1);r=dict(scope=__doc__,tag=name,seed=seed,hypotheticalSourceContactPoints=len(hyp),initial=report(z['field']),best=report(Y),rows=results,fieldSHA=H(Y.tobytes()),fileSHA=H(f.read_bytes()),releaseReady=False,seconds=time.time()-ts);(G/(name+'.json')).write_text(json.dumps(r,indent=2));print('DONE',r['best'])
