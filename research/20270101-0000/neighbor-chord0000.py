"""Numerical adaptive material bounds for a straight interpolation of
two independently exact material fields. Weyl singular bounds, products
and symmetric monotonicity perturbation bound. NOT exact interval math,
actual bone trajectory, fixed-owner interpolation, contact or release."""
from pathlib import Path
import numpy as np,json,sys,itertools,hashlib
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid0000');base,tag=sys.argv[1:3];a=np.load(D/(base+'.npz'));b=np.load(D/(tag+'.npz'));assert all(np.array_equal(a[k],b[k])for k in ['lo','n','step','pinScapula','pinHumerus']);n=a['n'];h=float(a['step'])
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')]);ia,ib=tetra_edges(n)
J0=J(a['field'],ia,ib,h);J1=J(b['field'],ia,ib,h);d=J1-J0;R0=a['referenceRotation'];R1=b['referenceRotation'];dr=R1-R0;normd=np.linalg.svd(d,compute_uv=False)[:,0];nr=np.linalg.norm(dr,2);N=len(J0);eps=1e-10
# exact sample maps use original endpoint field and linear chord only.
for t in [.25,.5,.75]:
 q={k:a[k]for k in a.files};q.update(field=(1-t)*a['field']+t*b['field'],referenceRotation=(1-t)*R0+t*R1);np.savez_compressed(D/(tag+f'-chord{t:g}.npz'),**q)
ids=np.arange(N);lo=np.zeros(N);hi=np.ones(N);bad=set();pending=set();history=[];bounded=0
for depth in range(13):
 if not len(ids):break
 mid=(lo+hi)/2;r=(hi-lo)/2;Jm=J0[ids]+mid[:,None,None]*d[ids];Rm=R0+mid[:,None,None]*dr;sv=np.linalg.svd(Jm,compute_uv=False);dd=r*normd[ids];sl=sv-dd[:,None]-eps;su=sv+dd[:,None]+eps;det=np.linalg.det(Jm);M=Rm.transpose(0,2,1)@Jm;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];rn=np.linalg.svd(Rm,compute_uv=False)[:,0];em=r*(nr*sv[:,0]+rn*normd[ids])+r*r*nr*normd[ids]+eps
 good=(sl[:,2]>=.5)&(su[:,0]<=2)&(np.prod(sl,axis=1)>=.5)&(np.prod(su,axis=1)<=2)&(sl[:,1]*sl[:,2]>=.5)&(su[:,0]*su[:,1]<=2)&(det>0)&(ev-em>=.005)
 viol=(sv[:,2]<.5)|(sv[:,0]>2)|(det<.5)|(det>2)|(sv[:,1]*sv[:,2]<.5)|(sv[:,0]*sv[:,1]>2)|(ev<.005);bad.update(map(int,ids[viol]));keep=~good&~viol;bounded+=int(good.sum());history.append(dict(depth=depth,cells=len(ids),bounded=int(good.sum()),sampleViolations=int(viol.sum()),unresolved=int(keep.sum()),unresolvedUniqueTets=int(len(np.unique(ids[keep])))));print(history[-1],flush=True)
 if depth==12:pending.update(map(int,ids[keep]));break
 i=ids[keep];l=lo[keep];u=hi[keep];m=mid[keep];ids=np.r_[i,i];lo=np.r_[l,m];hi=np.r_[m,u]
out=dict(scope=__doc__,base=base,target=tag,tets=N,boundedEntireChord=N-len(bad|pending),sampleViolationTets=len(bad),unresolvedTets=len(pending),sampleViolationIDs=sorted(bad)[:300],unresolvedIDs=sorted(pending)[:300],history=history,releaseReady=False);(G/(tag+'-chord-bound0000.json')).write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k not in ['scope','history','sampleViolationIDs','unresolvedIDs']},flush=True)
