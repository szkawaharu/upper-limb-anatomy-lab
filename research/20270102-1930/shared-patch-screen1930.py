"""Necessary compatibility screen for common injective source-coordinate patch.
No deformation is adopted; original maps and owner constraints unchanged.
A shared patch with *both full volumetric boundary maps* held requires their
exact agreement. The weaker material-only boundary must instead impose only
actual material boundary points and true owner constraints. Screen 2-Lipschitz
pairwise necessary conditions for those actual anchors separately.
"""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
G=Path('../grid1900');out=Path('../grid1930');S=.00555
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
def load(p):return np.load(p)
d=load(G/'deltoid-fresh1351900.npz');c=load(G/'serratus-fresh1351900-h12.npz');f=load(G/'serratus-localh3-fresh1900-meta.npz')
def evalz(z,x):
 j,w=weights(x,z['lo'],z['n'],float(z['step']));return np.einsum('ij,ijk->ik',w,z['field'][j])
def grid(z):return np.indices(tuple(z['n'])).reshape(3,-1).T*float(z['step'])+z['lo']
def mm(x):return np.c_[-(x[:,0]+14),1.7/S+x[:,2]-1341,x[:,1]+72+.08/S]
def read(p,dtype,cols):
 return np.fromfile(p,dtype).reshape(-1,cols)
P=Path('../grid1500/deltoid-raw');Q=Path('../grid1830/serratus')
rawD=mm(read(P/'v60DeltPost-rawAtlas.bin','<f8',3));rawS=mm(read(Q/'rawAtlas.bin','<f8',3));FD=read(P/'v60DeltPost-faces.bin','<u4',3);FS=read(Q/'faces.bin','<u4',3)
static=np.fromfile(Q/'proxyStatic.bin','u1').astype(bool)
ledger=json.load(gzip.open('research/20270102-1900/base1900-child-ledger.json.gz'));r=next(v for v in ledger if v['A']=='v60DeltPost' and v['B']=='v58Serratus');p=np.asarray(r['parentPairs']);assert len(p)==430
sourceD=rawD[FD[p[:,0]]];sourceS=rawS[FS[p[:,1]]];d0=sourceD.min((0,1));d1=sourceD.max((0,1));s0=sourceS.min((0,1));s1=sourceS.max((0,1));u0=np.minimum(d0,s0);u1=np.maximum(d1,s1)
# Existing owner nodes represent actual original deltoid constraints, including linked mid deltoid.
ids=np.union1d(d['pinScapula'],d['pinHumerus'])
dX=grid(d)[ids];dY=d['field'][ids];staticX=rawS[static]
def cross_check(a,ya,b,yb):
 if not len(a) or not len(b):return dict(count=0,maxRatio=None,witness=None)
 # all anchor pairs, block-wise; only a finite necessary screen
 count=0;maxr=-1.;witness=None;zero=0
 for i in range(0,len(a),256):
  sdist=cdist(a[i:i+256],b);tdist=cdist(ya[i:i+256],yb);bad=tdist>2*sdist+1e-8;count+=int(bad.sum());zero+=int(((sdist<1e-10)&(tdist>1e-8)).sum())
  ratio=tdist/np.maximum(sdist,1e-12);ij=np.unravel_index(ratio.argmax(),ratio.shape)
  if ratio[ij]>maxr:
   ii=i+ij[0];j=ij[1];maxr=float(ratio[ij]);witness=dict(sourceA=a[ii].tolist(),sourceB=b[j].tolist(),targetA=ya[ii].tolist(),targetB=yb[j].tolist(),sourceDistance=float(sdist[ij]),targetDistance=float(tdist[ij]))
 return dict(count=count,zeroSourceConflicts=zero,maxRatio=maxr,witness=witness,pairs=len(a)*len(b))
# Intersect every source triangle with all six box sides using line segments;
# collect exact-side (up to floating precision) surface crossing samples.
def side_points(X,F,lo,hi):
 T=X[F];boxmask=((T.max(1)>=lo)&(T.min(1)<=hi)).all(1);T=T[boxmask];pts=[]
 for ax in range(3):
  for val in (lo[ax],hi[ax]):
   for i,j in [(0,1),(1,2),(2,0)]:
    u,v=T[:,i],T[:,j];a=u[:,ax]-val;b=v[:,ax]-val
    sel=(a*b<=0)&(abs(a-b)>1e-12);x=u[sel]+(v[sel]-u[sel])*(a[sel]/(a[sel]-b[sel]))[:,None]
    x[:,ax]=val;x=x[((x>=lo-1e-9)&(x<=hi+1e-9)).all(1)];pts.extend(x.tolist())
 if not pts:return np.empty((0,3))
 x=np.array(pts);_,idx=np.unique(np.round(x,9),axis=0,return_index=True);return x[idx]
def inside(x,lo,hi):return ((x>=lo-1e-10)&(x<=hi+1e-10)).all(axis=-1)
# Mid deltoid also uses this chart; include its actual boundary trace.
rawM=mm(read(P/'v60DeltMid-rawAtlas.bin','<f8',3));FM=read(P/'v60DeltMid-faces.bin','<u4',3)
records=[]
boxes=[(f['lo'],f['lo']+(f['n']-1)*float(f['step']))]
for pad in (0,3,6,12,18):
 lo=np.floor((u0-pad)/3)*3;hi=np.ceil((u1+pad)/3)*3
 if np.any(lo<d['lo']) or np.any(hi>d['lo']+(d['n']-1)*float(d['step'])):continue
 if np.any(lo<c['lo']) or np.any(hi>c['lo']+(c['n']-1)*float(c['step'])):continue
 boxes.append((lo,hi))
for lo,hi in boxes:
 n=np.rint((hi-lo)/3).astype(int)+1;x=np.indices(tuple(n)).reshape(3,-1).T;bd=((x==0)|(x==n-1)).any(1);x=x[bd]*3+lo
 delta=np.linalg.norm(evalz(d,x)-evalz(c,x),axis=1)
 # Material-only boundary anchor set; boundary crossings from original triangles
 # evaluated by their original chart. Not a proof of sufficiency; negative
 # floating witnesses must be checked independently before exact exclusion.
 AD=np.r_[side_points(rawD,FD,lo,hi),side_points(rawM,FM,lo,hi)];AS=side_points(rawS,FS,lo,hi)
 pD=dX[inside(dX,lo,hi)];pY=dY[inside(dX,lo,hi)]
 pS=staticX[inside(staticX,lo,hi)]
 D=np.r_[AD,pD];DY=np.r_[evalz(d,AD),pY];A=np.r_[AS,pS];AY=np.r_[evalz(c,AS),pS]
 z=dict(lo=lo.tolist(),hi=hi.tolist(),parentPairsCompleteInside=int((inside(sourceD,lo,hi).all(1)&inside(sourceS,lo,hi).all(1)).sum()),allVolumeBoundaryNodes=len(x),numericalBoundaryConflictNodes=int((delta>1e-8).sum()),maxBoundaryMismatchMm=float(delta.max()),minBoundaryMismatchMm=float(delta.min()),actualDeltoidBoundary=len(AD),actualSerratusBoundary=len(AS),deltoidOwnerNodes=len(pD),serratusStaticRaw=len(pS),actualCrossAnchor2Lip=cross_check(D,DY,A,AY),ownerOnlyCrossAnchor2Lip=cross_check(pD,pY,pS,pS))
 records.append(z);print(lo,hi,'cover',z['parentPairsCompleteInside'],'vol bd',z['numericalBoundaryConflictNodes'],'actual anchors',len(D),len(A),'bad',z['actualCrossAnchor2Lip']['count'],'owner bad',z['ownerOnlyCrossAnchor2Lip']['count'],flush=True)
res=dict(scope=__doc__,sourceDeltaBounds=dict(post=[d0.tolist(),d1.tolist()],serratus=[s0.tolist(),s1.tolist()]),jointParentPairs=len(p),inputSHA={name:hashlib.sha256(v.read_bytes()).hexdigest()for name,v in [('deltoid',G/'deltoid-fresh1351900.npz'),('serratus',G/'serratus-fresh1351900-h12.npz'),('ledger',Path('research/20270102-1900/base1900-child-ledger.json.gz'))]},boxes=records,releaseReady=False)
(out/'shared-patch-screen1930.json').write_text(json.dumps(res,indent=2)+'\n')
