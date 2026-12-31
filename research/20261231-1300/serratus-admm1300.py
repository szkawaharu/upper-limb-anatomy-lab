"""Independent source guide fit via constrained ADMM with separate exact
material and ambient monotonicity checks. Static proxy node identity
constraint unchanged. Intermediate invalid iterates never accepted; best
feasible line-projected field only retained. Failure not infeasibility."""
from pathlib import Path
# Reuse initialization and exact metric from chart optimizer, replace tangent
# loop with fresh independent ADMM. No previous failed pose initialization.
s=Path('research/20261231-1300/serratus-chart1300.py').read_text()
s=s.replace("itmax=int(sys.argv[2]);coarseIters=int(sys.argv[3]);label=f'serratus-static-chart-h{h:g}'","itmax=int(sys.argv[2]);rho=float(sys.argv[3]);label=f'serratus-static-admm-h{h:g}-r{rho:g}'")
i=s.index('def extra(')
end=s.index("end=met(Y);assert good(end);",i)
rep="""# Fresh static identity, no stock failure used as accepted seed.
rho0=rho;rm=rho*.25;Km=g.graph(ia,ib,N);Ka=g.graph(ia0,ib0,N);L=A.T@diags(aw)@A+rho0*Km+rm*Ka+lam*K+diags(np.full(N,1e-7));fac=splu(L[free][:,free].tocsc());rhs0=A.T@(aw[:,None]*d0);aa,bb=ia.ravel(),ib.ravel();ac,bc=ia0.ravel(),ib0.ravel();I=np.eye(3);du=np.zeros((len(ia),3,3));dm=np.zeros((len(ia0),3,3));Y=node.copy();best=Y.copy();qBest=met(best);base=qBest;history=[{'iteration':0,**qBest}]
def div(v,a,b):
 return np.stack([np.bincount(b,weights=v[:,k],minlength=N)-np.bincount(a,weights=v[:,k],minlength=N)for k in range(3)],1)
for it in range(1,itmax+1):
 J=g.J(Y,ia,ib,h);J0=g.J(Y,ia0,ib0,h);C=np.empty_like(J);A0=J+du
 C[surf]=mat.area.proj(A0[surf]);C[~surf]=g.project(A0[~surf])if (~surf).any()else np.empty((0,3,3))
 B0=J0+dm;s0=.5*(B0+B0.transpose(0,2,1));v,V=np.linalg.eigh(s0);M=B0-s0+(V*np.maximum(v,.035)[:,None,:])@V.transpose(0,2,1)
 a=((C-du-I).transpose(0,2,1)*h).reshape(-1,3);b=((M-dm-I).transpose(0,2,1)*h).reshape(-1,3)
 d=np.zeros_like(node);d[free]=fac.solve((rhs0+rho0*div(a,aa,bb)+rm*div(b,ac,bc))[free]);Y=node+d
 J=g.J(Y,ia,ib,h);J0=g.J(Y,ia0,ib0,h);du+=J-C;dm+=J0-M
 if it%10==0 or it==itmax:
  q=met(Y);alpha=1.;trial=Y
  # Retain only exact numerical gates, including monotone. Line search
  # along newly computed numerical trial from independently safe best.
  while not good(q) and alpha>1e-4:
   alpha*=.5;trial=ch.project(best+alpha*(Y-best));q=met(trial)
  if good(q) and q['loss']<qBest['loss']:best=trial.copy();qBest=q
  history.append({'iteration':it,'raw':met(Y),'feasibleAlpha':alpha,'best':qBest});print(label,it,'guide',round(qBest['guideRMSmm'],4),'raw bad',history[-1]['raw']['badTets'],'alpha',alpha,'mono',round(qBest['monoMin'],4),'sec',round(time.time()-ts,1),flush=True)
 if time.time()-ts>250:break
Y=best
"""
s=s[:i]+rep+s[end:]
s=s.replace("end=met(Y);assert good(end);","end=met(Y);assert good(end);")
exec(compile(s,'serratus-admm-fit','exec'))
