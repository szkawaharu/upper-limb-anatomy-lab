"""Screen a possible common chart for the exact displayed two trapezius
components, preserving existing true and virtual owner support. Shared
grid support conflict is a sufficient-construction blocker only.
Pairwise upper Lipschitz violations are necessary for a common field
under the original material upper singular bound; no source reassignment."""
from pathlib import Path
import json,numpy as np,itertools,hashlib
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid0030');R=Path('/tmp/stock-midpoint0030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
U=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);uc=np.fromfile(D/'trap/trap-owner.u8','u1');assert len(U)==len(uc)and set(uc)=={0,1,2}
M=np.fromfile(D/'middle-canonical1430/canonical-mm.f64','<f8').reshape(-1,3);parent=np.fromfile(D/'neighbor-raw1430/v59TrapMiddle-parent.bin','<u4');sr=json.load(open(R/'receipt.json'));st=next(q for q in sr['source']if q['id']=='v59TrapMiddle');w=np.fromfile(R/'reference'/st['files']['weights']['name'],'<f4');assert (w==0).sum()==0 and (w[parent]==1).sum()==276;V=np.fromfile(R/'reference'/st['files']['rest']['name'],'<f4').reshape(-1,3).astype(float)/S;X=np.concatenate([U[uc==1],U[uc==2],M[w[parent]==1],V[w==1]])
sizes=[int((uc==1).sum()),int((uc==2).sum()),int((w[parent]==1).sum()),int((w==1).sum())];groups=np.repeat([1,2,3,3],sizes);assert len(X)==len(groups);allX=np.concatenate([U,M,V])
src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')])
rows=[]
for h in [24.,16.,12.,10.,8.,6.,4.,3.]:
 for ph in itertools.product([0,.5],repeat=3):
  off=np.array(ph)*h;lo=np.floor((allX.min(0)-off)/h)*h+off-h;hi=np.ceil((allX.max(0)-off)/h)*h+off+h;n=np.rint((hi-lo)/h).astype(int)+1
  j,w0=weights(X,lo,n,h);sets=[set(j[(groups==k)[:,None]&(w0>1e-12)].tolist())for k in [1,2,3]]
  inter=[len(sets[x]&sets[y])for x,y in [(0,1),(0,2),(1,2)]]
  rows.append(dict(stepMm=h,phase=ph,nodes=int(np.prod(n)),tets=int(6*np.prod(n-1)),ownerSupport=[len(x)for x in sets],conflictsTrunkClavicleTrunkScapulaClavicleScapula=inter,conflicts=sum(inter)))
rig=next(p['meta']['bones']for p in sr['poses']if p['angle']==135);Y=X.copy()
for k,g in [('clavicle',2),('scapula',3)]:
 q=rig[k];ix=groups==g;Y[ix]=Rotation.from_quat(q['q']).apply(X[ix]-np.array(q['rest'])/S)+np.array(q['p'])/S
checks=[]
for x,y in [(1,2),(1,3),(2,3)]:
 ia=np.flatnonzero(groups==x);ib=np.flatnonzero(groups==y);d,j=cKDTree(X[ib]).query(X[ia],k=min(8,len(ib)));p=np.repeat(ia,len(j[0]));q=ib[j.ravel()];ds=d.ravel();dy=np.linalg.norm(Y[p]-Y[q],axis=1);r=dy/np.maximum(ds,1e-30);bad=dy>2*ds+1e-8
 order=np.argsort(-r)[:12];checks.append(dict(owners=[x,y],pairsTested=len(r),minSourceMm=float(ds.min()),maxRatio=float(r.max()),upperBoundViolated=int(bad.sum()),witnesses=[dict(sourceA=X[p[i]].tolist(),sourceB=X[q[i]].tolist(),sourceDistanceMm=float(ds[i]),posedDistanceMm=float(dy[i]),ratio=float(r[i]))for i in order]))
out=dict(scope=__doc__,ownerCountsTrunkClavicleRawScapulaVirtualScapula=sizes,gridScreens=rows,nearestOwnerPairChecks=checks,releaseReady=False);(G/'trap-common-owner-screen0030.json').write_text(json.dumps(out,indent=2));print('owner counts',sizes,'best by spacing',[(h,min(r['conflicts']for r in rows if r['stepMm']==h),min(r['nodes']for r in rows if r['stepMm']==h))for h in sorted({r['stepMm']for r in rows},reverse=True)]);print([{k:v for k,v in q.items()if k!='witnesses'}for q in checks])
