"""Numerical necessary LP feasibility of the chosen reciprocal proxy
at actual135° with all common true owner equations. Ignores material,
monotone, forward contact and complete reciprocal checks. Infeasible
would invalidate this chosen linear normal guide, not prove physical
model impossibility or justify changing pins. Do not retain LP shape."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
m=load('mat','research/20261231-1000/component-material1000.py');g=m.p.g;g.grp=np.where(g.grp==8,7,g.grp);lo,n,node,ix,pin,owner,support,V,d,info=m.p.constraint(7,'slide',6,(1,1,0),135);assert info['targetResidualMm']<5e-8
rr=load('recip','research/20270101-0800/lat135-reciprocal-proxy0800.py').Reciprocal(g,lo,n,6)
pj,pw=g.weights(g.X[pin],lo,n,6);want=g.X[pin].copy();want[owner==2]=g.transform(want[owner==2],2,g.rigs[135]);I=np.unique(np.r_[pj.ravel(),*[r['j'].ravel()for r in rr.rows]]);N=3*len(I);j=np.searchsorted(I,pj)*3
R=[];C=[];A=[];b=[]
for k in range(3):
 R.extend(np.repeat(np.arange(len(pin))+k*len(pin),4));C.extend((j+k).ravel());A.extend(pw.ravel());b.extend(want[:,k])
E=coo_matrix((A,(R,C)),shape=(3*len(pin),N)).tocsr();R=[];C=[];A=[];v=[];rows=[];i=0;forced=[]
for r in rr.rows:
 rot=Rotation.from_rotvec(r['rv']);B=rot.apply(r['B']-r['a'])+r['b'];normal=rot.apply(r['normal']);lim=r['limit']+np.einsum('ij,ij->i',B,normal);jj=np.searchsorted(I,r['j'])*3;nn=len(jj);ids=np.arange(i,i+nn);R.extend(np.repeat(ids,12));C.extend((jj[:,:,None]+np.arange(3)[None,None,:]).ravel());A.extend((r['w'][:,:,None]*normal[:,None,:]).ravel());v.extend(lim);rows.append(dict(bone=r['bone'],rows=nn));i+=nn
Q=coo_matrix((A,(R,C)),shape=(i,N)).tocsr();ans=linprog(np.zeros(N),A_ub=Q,b_ub=v,A_eq=E,b_eq=b,bounds=[(None,None)]*N,method='highs',options={'time_limit':100})
out=dict(scope=__doc__,sourceGuideSHA=rr.sha,variables=N,truePinEqualityRows=E.shape[0],proxyRows=i,rows=rows,solverStatus=int(ans.status),solverMessage=str(ans.message),success=bool(ans.success),releaseReady=False)
if ans.success:out.update(maxPinResidualMm=float(np.abs(E@ans.x-b).max()),maxProxyResidualMm=float((Q@ans.x-v).max()))
# If infeasible, diagnose a minimal sum of individual nonnegative slacks;
# never use the resulting shape, and never change actual depth limits.
if ans.status==2:
 from scipy.sparse import hstack,eye,csr_matrix
 F=hstack([Q,-eye(i)]).tocsr();U=hstack([E,csr_matrix((E.shape[0],i))]).tocsr()
 x=linprog(np.r_[np.zeros(N),np.ones(i)],A_ub=F,b_ub=v,A_eq=U,b_eq=b,bounds=[(None,None)]*N+[(0,None)]*i,method='highs',options={'time_limit':120})
 out['slackDiagnosticStatus']=int(x.status)
 if x.success:
  slack=x.x[N:];j=0;ss=[]
  for r in rows:
   z=slack[j:j+r['rows']];ss.append(dict(bone=r['bone'],nonzero=int((z>1e-6).sum()),sum=float(z.sum()),max=float(z.max(initial=0))));j+=r['rows']
  out['slackDiagnostic']=ss;out['totalMinimumSlackMm']=float(slack.sum())
Path('research/20270101-0800/lat135-reciprocal-proxy-screen0800.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
