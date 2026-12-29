"""Localized free-vertex separation trial for the remaining mixed pectoralis pair.
Exact source support directions guide perturbations only; original attachments and
all existing contact, shape and material checks remain unchanged. No release claim.
"""
from pathlib import Path as P
import numpy as np,json,math
from collections import Counter
from scipy.spatial.transform import Rotation
R=P('research')
src=(R/'pec_three_fixed_axis_lp1230.py').read_text()
exec(compile(src[:src.index('# Local joint correction')],'source exact inputs','exec'))
O=P('test-results/v077-pec-two-support1300');O.mkdir(parents=True,exist_ok=True)
a=.000625;X,d=readpose(a);target=('v60PecStern','v60PecClav');k,l=target;f=raw[k]['F'][936];g=raw[l]['F'][1399];assert raw[k]['pin'][f].all() and raw[l]['pin'][g].sum()==1
A=rest[k][f];B=rest[l][g];AA=d[k][f];BB=d[l][g];assert classify(A,B)[0]=='separated'and classify(AA,BB)[0]=='segment'

# The first local correction moved only vertex748 and reactivated an original
# near-tangent pair [935,1711]. Preserve the actual prior separation of both.
f2=raw[k]['F'][935];g2=raw[l]['F'][1711]
assert classify(d[k][f2],d[l][g2])[0]=='separated'and 748 in g and 748 in g2 and not raw[l]['pin'][748]
opts=[(gap,rot,strict)for gap,rot,strict in rational_axes(A,B)if strict]
rot=Rotation.from_rotvec(rv*a)
opts1=[(gap,rot.apply(n))for gap,n,_ in opts]
opts2=[(gap,n)for gap,n,strict in rational_axes(d[k][f2],d[l][g2])if strict]
idx=int(np.flatnonzero(g==748)[0]);idx2=int(np.flatnonzero(g2==748)[0]);P1=d[l][748];C2=d[l][g2]
def constraint(F,G,n,ii,clear):
 o=F[0];v=(F-o)@n;w=(G-o)@n
 return float(v.min()-w[ii]-clear)
def solve2(N,r):
 # Minimum norm point in intersection of two closed halfspaces.
 sols=[np.zeros(3)]
 for i in range(2):
  sols.append(N[i]*min(0.,r[i]))
 G=N@N.T
 if np.linalg.det(G)>1e-15:sols.append(N.T@np.linalg.solve(G,r))
 return [z for z in sols if np.all(N@z<=r+1e-13)]
trials=[];best=None
for gap,n in opts1:
 for gap2,n2 in opts2:
  N=np.stack([n,n2])
  for clear in [1e-12,1e-10,1e-9,1e-8]:
   for clear2 in [max(0.,gap2*.5),1e-12,1e-10,1e-9]:
    rhs=np.array([constraint(AA,BB,n,idx,clear),constraint(d[k][f2],C2,n2,idx2,clear2)])
    for delta in solve2(N,rhs):
     C=BB.copy();C[idx]+=delta;C22=C2.copy();C22[idx2]+=delta
     x,L0=classify(AA,C);y,L1=classify(d[k][f2],C22);mv=float(norm(delta[None])[0]);r={'sourceGapMm':gap,'priorSecondGapMm':gap2,'clearanceProposalMm':[clear,clear2],'class':x,'class2':y,'measure':float(L0)**.5,'measure2':float(L1)**.5,'maxMovementMm':mv}
     trials.append(r)
     if x==y=='separated' and mv>0 and (best is None or mv<best[0]):best=(mv,C,r)
print('TWO_SUPPORT_SEARCH',json.dumps({'axes1':len(opts1),'axes2':len(opts2),'trialCount':len(trials),'best':best[2]if best else None}),flush=True)
if best is None:
 (O/'receipt.json').write_text(json.dumps({'trials':trials,'candidate':False,'releaseReady':False},indent=2));raise SystemExit(0)
Z=X.copy()
# Update all identical source coordinates by same displacement, including tetra boundary.
# Do not change any original fixed coordinate; refuse a conflicting duplicate.
for j,b in enumerate(g):
 if p[j]:continue
 v=B[j];delta=best[1][j]-BB[j]
 for i,name in enumerate(names):
  z=raw[name];m=mats[name];mask=(rest[name]==v).all(1)
  if (mask&z['pin']).any():raise RuntimeError('exact shared coordinate includes a hard pin')
  Z[off[i]:off[i+1]][mask]+=delta
  W=Z[off[i+3]:off[i+4]];mm=(m['W']==v).all(1);W[mm]+=delta
  W[m['I']]=Z[off[i]:off[i+1]][m['major']]
D={name:Z[off[i]:off[i+1]]for i,name in enumerate(names)}
assert classify(D[k][f],D[l][g])[0]=='separated' and classify(D[k][f2],D[l][g2])[0]=='separated'
for name in names:assert np.array_equal(D[name][raw[name]['pin']],d[name][raw[name]['pin']])
baseEx,baseTargets=exact_status(d,True);after,afterTargets=exact_status(D,True);before,shBefore,setsBefore=inspect(d);rr,sh,setsAfter=inspect(D);material=[]
for i,name in enumerate(names):
 m=mats[name];W=Z[off[i+3]:off[i+4]];prior=X[off[i+3]:off[i+4]];E=m['E'];assert np.array_equal(W[m['I']],D[name][m['major']])
 def deform(V):return np.stack([V[E[:,j]]-V[E[:,0]]for j in (1,2,3)],axis=2)@m['inv']
 J0=deform(prior);J=deform(W);jj=np.linalg.det(J);jj0=np.linalg.det(J0)
 F=raw[name]['F'];edges=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 def surf(V):
  ar=norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]));er=norm(V[edges[:,1]]-V[edges[:,0]]);return ar,er
 ar,er=surf(rest[name]);arp,erp=surf(D[name]);a0,e0=surf(d[name])
 material.append({'id':name,'minJ':float(jj.min()),'maxJ':float(jj.max()),'newBandOut':int((((jj<.5)|(jj>2))&((jj0>=.5)&(jj0<=2))).sum()),'bandOut':int(((jj<.5)|(jj>2)).sum()),'positiveCorrection':bool(positive_segment(determinant_coefficients(J0,J-J0),1.)),'areaBandOut':int(((arp/ar<.5)|(arp/ar>2)).sum()),'edgeBandOut':int(((erp/er<.5)|(erp/er>2)).sum())})
prev={(tuple(a),tuple(b))for a,b,p,q in baseTargets};post={(tuple(a),tuple(b))for a,b,p,q in afterTargets}
rec={'target':best[2],'removed':sorted(prev-post),'added':sorted(post-prev),'beforeCount':len(prev),'afterCount':len(post),'material':material,'pairHitsNewComparedCandidate':sum(len(setsAfter[key][0]-setsBefore[key][0])for key in spec),'pairUncertainNewComparedCandidate':sum(len(setsAfter[key][1]-setsBefore[key][1])for key in spec),'sharedBefore':shBefore,'sharedAfter':sh,'releaseReady':False}
f0=O/'two-support-diagnostic.npz';np.savez_compressed(f0,coordinatesMm=Z,offset=off,a=a);rec['artifactSHA']=H(f0.read_bytes())
print('MIXED_LOCAL_RESULT',json.dumps(rec),flush=True);(O/'receipt.json').write_text(json.dumps({'trials':trials,'result':rec,'releaseReady':False},indent=2))
