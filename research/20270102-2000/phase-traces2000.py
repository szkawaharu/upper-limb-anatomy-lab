"""Material-only boundary trace constraints, split at all H3 face-grid edges
and tetra face diagonals. Numerical diagnostic, not exact partition receipt.
Use exact source owner and static point constraints; avoid forcing arbitrary
empty-space boundary nodes to old chart values. Preserve previous source charts.
"""
from pathlib import Path
import numpy as np,json,sys,time,itertools
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.linalg import svd
from scipy.spatial.transform import Rotation
src=Path('research/20270102-1930/shared-patch-screen1930.py').read_text();exec(src[:src.index('records=[]')].replace(";f=load(G/'serratus-localh3-fresh1900-meta.npz')",''))
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('g.metrics=met')])
boxidx=int(sys.argv[1])if len(sys.argv)>1 else 0
ref=json.load(open(out/'shared-patch-proper-rotation1930.json'))['boxes'][0];bd=ref
boxes=[
([73.5,273,33],[97.5,289.5,85.5]),
([73.5,273,33],[99,291,87]),
([72,273,33],[97.5,291,87]),
([72,273,33],[99,289.5,87]),
([72,273,33],[99,291,85.5]),
([72,271.5,33],[99,291,87]),
([72,273,31.5],[99,291,87]),
([72,273,33],[100.5,291,87]),
([70.5,273,33],[99,291,87]),
([72,273,33],[99,292.5,87]),
([72,273,33],[99,291,88.5])]
lo=np.array(boxes[boxidx][0]);hi=np.array(boxes[boxidx][1]);assert inside(sourceD,lo,hi).all() and inside(sourceS,lo,hi).all()
h=1.5;out=Path('../grid2000');n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node)
def traces(X,F):
 T=X[F];mn=T.min(1);mx=T.max(1);sel=((mx>=lo)&(mn<=hi)).all(1);T=T[sel];mn=mn[sel];mx=mx[sel];points=[];coplanar=0;segments=0
 for ax in range(3):
  aa=[k for k in range(3)if k!=ax]
  for val in (lo[ax],hi[ax]):
   for i in np.flatnonzero((mn[:,ax]<=val)&(mx[:,ax]>=val)):
    t=T[i];v=t[:,ax]-val
    if np.all(abs(v)<1e-10):coplanar+=1;continue
    p=[]
    for j,k in ((0,1),(1,2),(2,0)):
     if abs(v[j])<1e-10:p.append(t[j].copy())
     if v[j]*v[k]<0:p.append(t[j]+(t[k]-t[j])*(v[j]/(v[j]-v[k])))
    if not p:continue
    p=np.unique(np.round(p,12),axis=0);p[:,ax]=val
    if len(p)==1:
     if inside(p,lo,hi)[0]:points.append(p[0])
     continue
    assert len(p)==2,(i,p)
    a,b=p;u=b-a;t0=0.;t1=1.
    for k in aa:
     if abs(u[k])<1e-12:
      if a[k]<lo[k]-1e-10 or a[k]>hi[k]+1e-10:t0=2.;break
      continue
     q=sorted([(lo[k]-a[k])/u[k],(hi[k]-a[k])/u[k]]);t0=max(t0,q[0]);t1=min(t1,q[1])
    if t0>t1+1e-12:continue
    ts=[t0,t1]
    for k in aa:
     if abs(u[k])>1e-12:
      ts.extend(q for q in (np.arange(lo[k],hi[k]+1e-9,h)-a[k])/u[k] if t0<q<t1)
    ud=u[aa[0]]-u[aa[1]];ad=(a[aa[0]]-lo[aa[0]])-(a[aa[1]]-lo[aa[1]])
    if abs(ud)>1e-12:
     ts.extend(q for q in (np.arange(-(n[aa[1]]-1),n[aa[0]])*h-ad)/ud if t0<q<t1)
    points.extend(np.clip(a+np.array(ts)[:,None]*u,lo,hi));segments+=1
 p=np.array(points).reshape(-1,3);_,idx=np.unique(np.round(p,10),axis=0,return_index=True)
 return p[idx],dict(segments=segments,coplanar=coplanar,points=len(idx))
AD,qD=traces(rawD,FD);AM,qM=traces(rawM,FM);AS,qS=traces(rawS,FS);assert not(qD['coplanar']+qM['coplanar']+qS['coplanar'])
stat=staticX[inside(staticX,lo,hi)];pD=dX[inside(dX,lo,hi)];pY=dY[inside(dX,lo,hi)]
X=np.r_[AD,AM,AS,stat,pD];Y=np.r_[evalz(d,AD),evalz(d,AM),evalz(c,AS),stat,pY]
j,w=weights(X,lo,n,h);E=coo_matrix((w.ravel(),(np.repeat(np.arange(len(X)),4),j.ravel())),shape=(len(X),N)).tocsr();E.eliminate_zeros()
support=np.unique(E.indices);A=E[:,support].toarray();U,s,V=svd(A,full_matrices=False,lapack_driver='gesdd');rank=int((s>1e-10).sum());V0=V[:rank];P=V0.T@V0
# Orthogonal affine projection with exact numerical residual check.
target=(U[:,:rank].T@Y)/s[:rank,None];Ypart=V0.T@target
maxres=float(abs(A@Ypart-Y).max())
# When a coordinate is uniquely determined by equality constraints, screen
# all such node pairs; conflicting exact trace anchors may still be avoided
# by finer lattice. No synthetic over-constraint introduced.
forcedLocal=np.flatnonzero(np.diag(P)>1-1e-9);forced=support[forcedLocal]
XX=node[forced];YY=Ypart[forcedLocal];rr=cdist(XX,XX);tt=cdist(YY,YY);bad=(tt>2*rr+1e-7);i,k=np.unravel_index(np.argmax(tt/np.maximum(rr,1e-12)),rr.shape)
rec=dict(scope=__doc__,box=boxidx,h=h,lo=lo.tolist(),hi=hi.tolist(),traces=dict(post=qD,mid=qM,serratus=qS),staticPoints=len(stat),deltoidOwnerNodes=len(pD),totalConstraints=len(X),supportNodes=len(support),rank=rank,projectionResidualMm=maxres,forcedNodes=len(forced),forced2LipBadPairs=int(bad.sum()//2),forced2LipMax=float((tt/np.maximum(rr,1e-12)).max()),witness=dict(sourceA=XX[i].tolist(),sourceB=XX[k].tolist(),targetA=YY[i].tolist(),targetB=YY[k].tolist()),releaseReady=False)
print(rec,flush=True);(out/f'phase-traces2000-{boxidx}-h{h:g}.json').write_text(json.dumps(rec,indent=2)+'\n')

# numerical strong monotonicity of all equality-implied fixed node pairs
i,j=np.triu_indices(len(XX),1);xx=XX[i]-XX[j];yy=YY[i]-YY[j];rr=np.sum(xx*xx,axis=1);rr=np.sqrt(rr);xx/=rr[:,None];yy/=rr[:,None]
refRot=max(bd['properRotationNumericalScreen'],key=lambda q:q['min'])
T=Rotation.from_rotvec(refRot['rotvec']).as_matrix()
v=np.sum((xx@T.T)*yy,axis=1); k=int(v.argmin());print('forced mono',v[k],int((v<.005).sum()),XX[i[k]].tolist(),XX[j[k]].tolist(),flush=True)
rec['forcedMono']=dict(min=float(v[k]),bad=int((v<.005).sum()),xA=XX[i[k]].tolist(),xB=XX[j[k]].tolist(),yA=YY[i[k]].tolist(),yB=YY[j[k]].tolist(),rotation=refRot['rotvec'])
(out/f'phase-traces2000-{boxidx}-h{h:g}.json').write_text(json.dumps(rec,indent=2)+'\n')
