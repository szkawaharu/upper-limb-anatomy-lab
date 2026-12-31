"""Research-only numerical linear feasibility screen for coupled but
separate LAT charts. Fix every real source owner (no new owners); use
exactly-verified source separating axes and source-conforming parent
cut vertices, NOT rejected posed coordinates. Test transported axes
at actual135° with positive source-related separation margin.
This LP ignores material, bone and all unselected contact checks:
success is only a feasibility hint, failure is only a fixed-axis/
grid restriction, never an anatomy impossibility or release claim.
Do not use LP positions as accepted muscle geometry."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,importlib.util
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
H=lambda b:hashlib.sha256(b).hexdigest()
sp=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(sp);sp.loader.exec_module(g)
mode=sys.argv[1];axisMode=sys.argv[2] if len(sys.argv)>2 else 'global';assert axisMode in ['global','local','humerus','scapula','half'];G=Path('../grid0700');R=Path('research/20270101-0730');ledger=json.load(gzip.open(R/'lat135-cross-separator-ledger0730.json.gz'));assert ledger['sourceSHA']==H(g.X0.tobytes())and ledger['sourceFaceSHA']==H(g.F.astype('<u4').tobytes());rows=ledger['rows'][mode]['separatorRows']
refs=json.load(open(G/'lat135-joined78-reference0700.json'))['rows'];ref=np.array(next(r['reference']for r in refs if r['mode']==mode));refn=np.linalg.inv(ref).T
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
grp0=np.isin(g.grp[g.ids],[7,8]);pp=g.ids[grp0];oo=g.owners[grp0];owners=[k for k in [0,1,2] if (oo==k).any() and (mode!='slide' or k!=1)];trees={k:cKDTree(g.X[pp[oo==k]]) for k in owners};rv={0:np.zeros(3),1:Rotation.from_quat(g.rigs[135]['scapula']['q']).as_rotvec(),2:Rotation.from_quat(g.rigs[135]['humerus']['q']).as_rotvec()}
def axis(r):
 n0=np.array(r['unitAxis'])
 if axisMode=='global':return refn@n0
 if axisMode in ('humerus','scapula','half'):return Rotation.from_rotvec(rv[2] if axisMode=='humerus' else rv[1] if axisMode=='scapula' else .5*rv[2]).apply(n0)
 center=g.X[g.F[np.array(r['parents'])]].mean((0,1));ds=np.array([trees[k].query(center)[0] for k in owners]);w=1/(ds+1)**2;w/=w.sum();v=sum(x*rv[k] for x,k in zip(w,owners));return Rotation.from_rotvec(v).apply(n0)
tags={'fixed':['component135-checkpoint-g7-fixed-h6-p110-r0.5-m0.01','component135-checkpoint-g8-fixed-h6-p110-r0.6-m0.01'],'slide':['guarded135-checkpoint-g7-slide-h6-p110-r0.5-m0.01','guarded135-checkpoint-g8-slide-h6-p110-r0.7-m0.01']}[mode]
# Load only immutable source coordinates and indexing from old parts.
class P:
 def __init__(self,tag):
  self.d=D=G/(tag+'-part');r=json.load(open(D/'receipt.json'));z=np.load(G/(tag+'.npz'));q=json.load(open(G/(tag+'.json')));assert H((G/(tag+'.npz')).read_bytes())==q['fileSHA'] and r['fieldSHA']==q['fieldSHA']
  def rd(k,t,hh,m):
   b=(D/(k+'.bin')).read_bytes();assert H(b)==r[hh];return np.frombuffer(b,t).reshape(-1,m)
  X=rd('source-mm','<f8','sourceMmSHA',3);F=rd('faces','<u4','facesSHA',3);pa=rd('parents','<u4','globalParentsSHA',1).ravel();self.groups=r['group'];order=np.argsort(pa,kind='stable');uu,first,count=np.unique(pa[order],return_index=True,return_counts=True);wanted=set(q['parents'][0 if self.groups==7 else 1]for q in rows);self.source={}
  for k,i,j in zip(uu,first,count):
   if int(k) not in wanted:continue
   ids=np.unique(F[order[i:i+j]]);self.source[int(k)]=g.weights(X[ids],z['lo'],z['n'],float(z['step']))
  assert set(self.source)==wanted
  ss=(g.grp[g.ids]==self.groups)&((g.owners!=1)if mode=='slide'else True);self.pin=g.ids[ss];po=g.owners[ss];self.PJ,self.PW=g.weights(g.X[self.pin],z['lo'],z['n'],float(z['step']));want=g.X[self.pin].copy()
  for k in [1,2]:want[po==k]=g.transform(want[po==k],k,g.rigs[135])
  self.want=want;self.nodes=np.unique(np.concatenate([self.PJ.ravel()]+[x[0].ravel()for x in self.source.values()]));self.fieldSHA=q['fieldSHA']
p,q=map(P,tags);off={7:0,8:3*len(p.nodes)};nvar=3*(len(p.nodes)+len(q.nodes));aux=nvar
def ix(P,J):return 3*np.searchsorted(P.nodes,J)+off[P.groups]
# Linear equalities: same source owner material point at measured rig.
rr=[];cc=[];vv=[];rhs=[];idx0=0
for a in [p,q]:
 J=ix(a,a.PJ)
 for h in range(3):
  n=len(J);rr.extend(np.repeat(np.arange(idx0,idx0+n),4));cc.extend((J+h).ravel());vv.extend(a.PW.ravel());rhs.extend(a.want[:,h]);idx0+=n
Aeq=coo_matrix((vv,(rr,cc)),shape=(idx0,nvar+len(rows))).tocsr()
# Halfspace separation with source positive gap fraction and a free plane scalar per pair.
rr=[];cc=[];vv=[];rhs2=[];idx0=0
for k,r in enumerate(rows):
 n=axis(r);n=n/np.linalg.norm(n);margin=min(.02,.1*r['sourceGapMm'])
 for a,sg,jp in [(p,1,0),(q,-1,1)]:
  J,W=a.source[r['parents'][jp]];J=ix(a,J);N=len(J);row=np.arange(idx0,idx0+N)
  rr.extend(np.repeat(row,12));cc.extend((J[:,:,None]+np.arange(3)[None,None,:]).ravel());vv.extend((sg*W[:,:,None]*n[None,None,:]).ravel());rr.extend(row);cc.extend(np.full(N,aux+k));vv.extend(np.full(N,-sg));rhs2.extend(np.full(N,-margin*.5));idx0+=N
Aub=coo_matrix((vv,(rr,cc)),shape=(idx0,nvar+len(rows))).tocsr();rhs=np.array(rhs);rhs2=np.array(rhs2)
print(mode,'vars',nvar+len(rows),'eq',Aeq.shape,'inequalities',Aub.shape,'nnz',Aub.nnz,flush=True)
res=linprog(np.zeros(nvar+len(rows)),A_ub=Aub,b_ub=rhs2,A_eq=Aeq,b_eq=rhs,bounds=[(None,None)]*(nvar+len(rows)),method='highs',options={'time_limit':150})
out=dict(scope=__doc__,mode=mode,axisMode=axisMode,angle=135,sourceLedgerSHA=H((R/'lat135-cross-separator-ledger0730.json.gz').read_bytes()),sourceFieldSHAs=[p.fieldSHA,q.fieldSHA],groups=[7,8],sourcePairCount=len(rows),variables=nvar+len(rows),pinEqualityRows=Aeq.shape[0],halfspaceRows=Aub.shape[0],solverStatus=int(res.status),solverMessage=str(res.message),success=bool(res.success),releaseReady=False)
if res.success:out.update(maxPinResidualMm=float(np.abs(Aeq@res.x-rhs).max()),maxHalfspaceResidualMm=float((Aub@res.x-rhs2).max()))
(R/f'lat135-cross-separation-screen-{mode}-{axisMode}0730.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
