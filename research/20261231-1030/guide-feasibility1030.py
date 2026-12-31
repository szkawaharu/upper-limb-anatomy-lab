"""Independent linear least-squares stock guide under exact pin equalities
only, with numerical optimality residual. Reports a guide fitting comparison,
not material/contact feasibility or clinical accuracy. A stock target is a
soft visual reference and may conflict with actual owner transforms."""
import importlib.util,sys,json,numpy as np
from pathlib import Path
from scipy.sparse.linalg import LinearOperator,lsmr
P=Path('research/20261231-1030')
def load(n,f):
 s=importlib.util.spec_from_file_location(n,P/f);a=importlib.util.module_from_spec(s);s.loader.exec_module(a);return a
m=load('joint','coupled-contact1030.py');gm=load('guide','guide-objective1030.py');rows=[]
for c,ch in m.charts.items():
 g=gm.Guide(m,ch);w=np.sqrt(g.area);A=g.A;ref=ch.project(ch.node);N=ch.N
 def project(x):
  q=np.array(x,copy=True);q[ch.support]-=ch.V.T@(ch.V@q[ch.support]);return q
 def av(x):return w*(A@project(x))
 def at(y):return project(A.T@(w*y))
 L=LinearOperator((len(w),N),matvec=av,rmatvec=at,dtype=float)
 Y=ref.copy();sol=[]
 for k in range(3):
  b=w*(g.target[:,k]-A@ref[:,k]);r=lsmr(L,b,atol=1e-12,btol=1e-12,maxiter=4000);Y[:,k]+=project(r[0]);sol.append({'axis':k,'status':int(r[1]),'iterations':int(r[2]),'residualNorm':float(r[3]),'normalResidualNorm':float(r[4]),'operatorNorm':float(r[5])})
 Y=ch.project(Y);stats=g.measure(Y);mat=m.mat.metrics(m.g.J(Y,ch.ia,ch.ib,m.h),ch.surf);idx=np.searchsorted(ch.ix,ch.pin);direct=np.linalg.norm(ch.Ypin-g.target[idx],axis=1)
 rows.append({'group':c,'mode':m.mode,'stockGuideRMSMm':stats['rmsMm'],'area':stats['area'],'stockGuideSquared':stats['squared'],'material':mat,'pinTargetDiffMedianMm':float(np.median(direct)),'pinTargetDiffMaxMm':float(direct.max()),'optimizer':sol,'pinRowMaxResidualMm':float(np.max(np.abs(ch.V@Y[ch.support]-ch.d)))})
 print(rows[-1],flush=True)
out={'scope':__doc__,'mode':m.mode,'groups':rows,'overallGuideRMSMm':float(np.sqrt(sum(x['stockGuideSquared']for x in rows)/sum(x['area']for x in rows))),'releaseReady':False}
(Path('../grid1000/coupled1030')/f'guide-feasibility-{m.mode}.json').write_text(json.dumps(out,indent=2))
