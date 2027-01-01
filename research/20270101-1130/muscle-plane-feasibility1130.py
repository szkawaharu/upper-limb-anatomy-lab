"""First-order feasibility diagnostic of current exact-contact separating
planes, not a geometry candidate or a seed. Use current rejected field
solely to quantify if local free source supports could satisfy proposed
planes and material tangent simultaneously. Never save proposed displacements."""
from pathlib import Path
import json,gzip,hashlib,sys,os,numpy as np,itertools
from scipy.sparse import coo_matrix,csr_matrix,vstack,hstack,eye
from scipy.optimize import linprog
D=Path('../grid1400');G=Path('../grid1130');tag=sys.argv[1];z=np.load(D/(tag+'.npz'));Y=z['field'];lo=z['lo'];n=z['n'];h=float(z['step']);T=z['referenceRotation'];N=len(Y);fixed=np.union1d(z['pinScapula'],z['pinHumerus']);kind=os.environ.get('QA_GUIDE_KIND','dynamic-separating-guides');g=json.load(gzip.open(G/(tag+'-'+kind+'.json.gz')));assert len(g)>0
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(s[s.index('def scalar('):s.index('def evaluate(Y)')])
X=np.array([q['sourceVerticesMm']for q in g]);j,w=weights(X.reshape(-1,3),lo,n,h);j=j.reshape(-1,3,4);w=w.reshape(-1,3,4);axes=np.array([q['planeAxis']for q in g]);plane=np.array([q['planeUpperMm']for q in g]);P=np.einsum('ijk,ijkl->ijl',w,Y[j]);rhsP=plane[:,None]-np.einsum('ijk,ik->ij',P,axes);support=np.unique(j[w>1e-12]);assert not np.intersect1d(support,fixed).size
# Add face-neighbor lattice nodes for local smoothing freedom only.
coords=np.indices(tuple(n)).reshape(3,-1).T;nodes=set(support.tolist())
rings=int(os.environ.get('QA_RINGS','1'));front=set(nodes)
for radius in range(rings):
 new=set()
 for i in front:
  for ax in range(3):
   for sign in [-1,1]:
    c=coords[i].copy();c[ax]+=sign
    if (c>=0).all()and(c<n).all():new.add(int(np.ravel_multi_index(c,tuple(n))))
 front=new-nodes;nodes|=new
active=np.setdiff1d(np.array(sorted(nodes)),fixed);mark=np.zeros(N,bool);mark[active]=True;loc=np.full(N,-1,int);loc[active]=np.arange(len(active));nv=3*len(active);ng=len(g)
ia,ib=tetra_edges(n);aff=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));A=J(Y,ia[aff],ib[aff],h);vals,GJ=scalar(A,True);aa=loc[ia[aff]];bb=loc[ib[aff]]
cg=GJ.transpose(0,1,3,2).reshape(-1,9)/h;ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(aff)*7),9)
M0=coo_matrix((np.r_[cg[la],-cg[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,nv)).tocsr();b0=(vals-lim).ravel();assert b0.min(initial=0)>-1e-8;b0=np.maximum(b0,0);b0-=np.minimum(.00005,b0*.4)
# Plane constraints use one non-negative slack for the 3 vertices of each
# witness. Signed RHS may be negative (currently contacting).
r=[];c=[];v=[]
for i in range(ng):
 for t in range(3):
  a=loc[j[i,t]];ww=w[i,t];ok=(a>=0)&(ww>1e-14)
  for aa0,ww0 in zip(a[ok],ww[ok]):
   for k in range(3):r.append(3*i+t);c.append(3*aa0+k);v.append(float(ww0*axes[i,k]))
MP=coo_matrix((v,(r,c)),shape=(3*ng,nv)).tocsr();sl=coo_matrix((-np.ones(3*ng),(np.arange(3*ng),np.repeat(np.arange(ng),3))),shape=(3*ng,ng)).tocsr()
r=[];c=[];v=[];b=[]
for i in active:
 for ax in range(3):
  for sign in [-1,1]:
   cc=coords[i].copy();cc[ax]+=sign
   if np.any(cc<0)or np.any(cc>=n):continue
   k=np.ravel_multi_index(cc,tuple(n))
   if mark[k]and k<i:continue
   for t in range(3):
    for d in [1,-1]:
     r.append(len(b));c.append(3*loc[i]+t);v.append(d)
     if mark[k]:r.append(len(b));c.append(3*loc[k]+t);v.append(-d)
     b.append(1.)
MS=coo_matrix((v,(r,c)),shape=(len(b),nv)).tocsr();I=eye(nv,format='csr');Z=lambda m,n:csr_matrix((m,n));out=[]
variant=os.environ.get("QA_VARIANT","full");trusts=[.35,.75,1.5]if variant=="full" else ([20.]if variant=="planes-only-wide"else ([2.]if variant=="full-two"else ([3.]if variant=="full-three"else [1.5])))
for trust in trusts:
 take=b0<np.asarray(abs(M0).sum(1)).ravel()*trust+1e-9;M=M0[take];rr=b0[take];Msm=MS
 if variant in ("no-material","planes-only","planes-only-wide"):M=Z(0,nv);rr=np.empty(0)
 if variant in ("planes-only","planes-only-wide"):Msm=Z(0,nv)
 mat=vstack([hstack([M,Z(M.shape[0],nv+ng)]),hstack([Msm,Z(Msm.shape[0],nv+ng)]),hstack([MP,Z(MP.shape[0],nv),sl]),hstack([I,-I,Z(nv,ng)]),hstack([-I,-I,Z(nv,ng)])],format='csr')
 ans=linprog(np.r_[np.zeros(nv),np.full(nv,.0005),np.ones(ng)],A_ub=mat,b_ub=np.r_[rr,np.full(Msm.shape[0],trust*.5),rhsP.ravel(),np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv+[(0,None)]*ng,method='highs-ipm',options={'time_limit':float(os.environ.get('QA_LP_TIME','90')),'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
 q=dict(guideKind=kind,variant=variant,supportRings=rings,trustMm=trust,solver=str(ans.message),activeNodes=len(active),sourceSupportNodes=len(support),planeGuides=ng,affectedMaterialTets=len(aff),rows=mat.shape[0],success=bool(ans.success))
 if ans.success:
  ss=ans.x[2*nv:];q.update(slackSumMm=float(ss.sum()),maxSlackMm=float(ss.max(initial=0)),guidesNonzeroSlack=int((ss>1e-6).sum()),guidesSlackOverP05=int((ss>.05).sum()),slackIndices=[{'guide':int(i),'slackMm':float(ss[i])}for i in np.flatnonzero(ss>1e-6)])
 out.append(q);print(q,flush=True)
 # Deliberately discard displacement - no shape generated, saved or seeded.
report=dict(scope=__doc__,tag=tag,rows=out,releaseReady=False);(G/(tag+'-plane-feasibility'+(''if kind=='dynamic-separating-guides'else '-'+kind)+(''if variant=='full'else '-'+variant)+(''if rings==1 else '-rings'+str(rings))+'.json')).write_text(json.dumps(report,indent=2))
