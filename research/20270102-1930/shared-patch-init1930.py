"""Source-local common H3 patch, conservative actual-material-trace boundary
support constraints, original owner/proxy support. No candidate adopted until
exact material, encoded child mesh, surrounding continuity and bone audit.
"""
from pathlib import Path
import numpy as np,json,sys,hashlib,time,itertools
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
G=Path('../grid1900');O=Path('../grid1930');S=.00555
src=Path('research/20270102-1930/shared-patch-screen1930.py').read_text();exec(src[:src.index('records=[]')])
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('g.metrics=met')])
lo=np.array([72.,273.,33.]);hi=np.array([99.,291.,87.]);h=3.;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node)
def ids(x):return np.ravel_multi_index(tuple(x.T),tuple(n))
def boundary_support(X,F):
 T=X[F];mn=T.min(1);mx=T.max(1);sel=((mx>=lo)&(mn<=hi)).all(1);mn=mn[sel];mx=mx[sel];support=set();cells=0
 for ax in range(3):
  aa=[k for k in range(3)if k!=ax]
  for side,v in ((0,lo[ax]),(n[ax]-1,hi[ax])):
   ii=np.flatnonzero((mn[:,ax]<=v)&(mx[:,ax]>=v))
   for i in ii:
    # Closed overlapping side cells, including ties, conservative.
    low=np.maximum(0,np.ceil((mn[i,aa]-lo[aa])/h-1).astype(int));high=np.minimum(n[aa]-2,np.floor((mx[i,aa]-lo[aa])/h).astype(int))
    for u in range(low[0],high[0]+1):
     for w0 in range(low[1],high[1]+1):
      cells+=1
      for a in [0,1]:
       for b in [0,1]:
        x=np.zeros(3,int);x[ax]=side;x[aa]=[u+a,w0+b];support.add(int(ids(x[None])[0]))
 return np.array(sorted(support),int),cells
bdD,cD=boundary_support(rawD,FD);bdM,cM=boundary_support(rawM,FM);bdD=np.union1d(bdD,bdM)
bdS,cS=boundary_support(rawS,FS)
# Exact owner proxy guarantee: all support nodes of any static raw points.
stat=staticX[inside(staticX,lo,hi)];j,w=weights(stat,lo,n,h);ss=np.unique(j[w>1e-12]);fixS=np.union1d(bdS,ss)
# Deltoid true owner points reconstructed from stock source weights.
R=Path('/tmp/stock-component1000');sr=json.load(open(R/'receipt.json'));ownerPoints=[]
for k,raw in [('v60DeltMid',rawM),('v60DeltPost',rawD)]:
 r=next(x for x in sr['source']if x['id']==k);ff=r['files'];w=np.fromfile(R/'reference'/ff['weights']['name'],'<f4');vt=read(R/'reference'/ff['rest']['name'],'<f4',3).astype(float)/S;p=np.fromfile(P/f'{k}-parent.bin','<u4');z=np.r_[raw[(w[p]==0)|(w[p]==1)],vt[(w==0)|(w==1)]];ownerPoints.extend(z[inside(z,lo,hi)].tolist())
own=np.array(ownerPoints).reshape(-1,3);ownids=np.empty(0,int)
if len(own):
 j,w=weights(own,lo,n,h);ownids=np.unique(j[w>1e-12])
fixD=np.union1d(bdD,ownids);overlap=np.intersect1d(fixD,fixS);sdOverlap=np.intersect1d(bdS,ss)
Yd=evalz(d,node);Ys=evalz(c,node)
diff=np.linalg.norm(Yd[overlap]-Ys[overlap],axis=1)
staterr=np.linalg.norm(Ys[ss]-node[ss],axis=1)
res=dict(scope=__doc__,lo=lo.tolist(),hi=hi.tolist(),nodeCount=N,boundaryD=len(bdD),boundaryS=len(bdS),deltoidActualOwnerPoints=len(own),serratusStaticPoints=len(stat),serratusStaticSupports=len(ss),crossChartOverlap=int(len(overlap)),crossOverlapMismatch=float(diff.max(initial=0)),serratusBoundaryStaticOverlap=len(sdOverlap),oldSerratusStaticSupportMaxDeviation=float(staterr.max(initial=0)),releaseReady=False);print(res,flush=True)
if diff.max(initial=0)>1e-8 or np.linalg.norm(Ys[sdOverlap]-node[sdOverlap],axis=1).max(initial=0)>1e-8:
 res['stop']='Conservative support-node assignments conflict; exact point constraints may still be feasible.';(O/'shared-patch-init1930.json').write_text(json.dumps(res,indent=2));sys.exit()
# Assign actual material boundary nodes to the unchanged old maps;
# true static supports identity. Free all other patch boundary nodes with
# no material; this does not preserve empty ambient space outside patch.
fixed=np.union1d(fixD,fixS);free=np.setdiff1d(np.arange(N),fixed);ref=(Yd+Ys)/2;ref[fixD]=Yd[fixD];ref[fixS]=Ys[fixS];ref[ss]=node[ss];assert np.allclose(ref[bdS],Ys[bdS],atol=1e-9)
ia,ib=tetra_edges(n);aa=ia.ravel();bb=ib.ravel();K0=graph(ia,ib,N)
# find reference rotation maximizing sampled cross-boundary strong-monotone
# compatibility; this is a mathematical gauge, not an altered bone pose.
DX=node[fixed];DY=ref[fixed];X=DX-DX.mean(0);Y=DY-DY.mean(0);U,_,V=np.linalg.svd(X.T@Y);rot=V.T@U.T
if np.linalg.det(rot)<0:V[-1]*=-1;rot=V.T@U.T
rots=[('identity',np.eye(3)),('deltoid',d['referenceRotation']),('procrustes',rot)]
ii,jj=np.triu_indices(len(DX),1);xx=DX[ii]-DX[jj];yy=DY[ii]-DY[jj];rr=np.sum(xx*xx,1);rotStats=[]
for name,T in rots:
 m=np.sum((xx@T.T)*yy,1)/rr;rotStats.append(dict(name=name,min=float(m.min()),pairsBelow005=int((m<.005).sum())))
res['fixed']=len(fixed);res['referenceRotationNecessaryScreen']=rotStats;print('rotation',rotStats,flush=True)
# Any pair farther than 2x after deformation contradicts the full patch
# material bound, using actual support assignments (not true-point necessity).
dist=np.linalg.norm(yy,axis=1)/np.sqrt(rr);res['supportPair2LipMax']=float(dist.max());res['supportPair2LipViolations']=int((dist>2+1e-10).sum())
if res['supportPair2LipViolations']:
 res['stop']='Conservative assigned supports violate 2-Lipschitz; not a proof for exact material boundary traces.';(O/'shared-patch-init1930.json').write_text(json.dumps(res,indent=2));sys.exit()
T=rots[int(np.argmin([q['pairsBelow005']for q in rotStats]))][1]
def assess(Y):
 A=J(Y,ia,ib,h);r=met(A);M=T.T@A;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];r.update(monoMin=float(ev.min()),monoBad=int((ev<.005).sum()));return r
def projM(A):
 C=proj(A);M=T.T@C;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];k=np.clip((.025-ev)/np.maximum(1-ev,1e-12),0,1);return C*(1-k[:,None,None])+T*k[:,None,None]
mu=1e-5;L=K0+diags(np.full(N,mu));fac=splu(L[free][:,free].tocsc());fixTerm=L[free][:,fixed]@ref[fixed];Y=ref.copy();dual=np.zeros((len(ia),3,3));best=assess(Y);history=[];ts=time.time()
for it in range(1,301):
 A=J(Y,ia,ib,h);C=projM(A+dual);tar=(C-dual).transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=tar[:,i],minlength=N)-np.bincount(aa,weights=tar[:,i],minlength=N)for i in range(3)],1)+mu*ref
 Y[free]=fac.solve(rhs[free]-fixTerm);Y[fixed]=ref[fixed];dual+=J(Y,ia,ib,h)-C
 if it%25==0 or it==1:
  q=assess(Y);history.append(dict(iteration=it,metrics=q));print(it,q['badTets'],q['monoBad'],q['monoMin'],flush=True)
  if q['badTets']+q['monoBad']<best['badTets']+best['monoBad']:best=q
  if not(q['badTets']or q['monoBad']):
   np.savez_compressed(O/'shared-patch-init1930.npz',field=Y,lo=lo,n=n,step=h,referenceRotation=T,fixed=fixed,bdD=bdD,bdS=bdS,staticSupports=ss);break
res.update(best=best,history=history,seconds=time.time()-ts,materialPass=not(best['badTets']or best['monoBad']));(O/'shared-patch-init1930.json').write_text(json.dumps(res,indent=2)+'\n')
