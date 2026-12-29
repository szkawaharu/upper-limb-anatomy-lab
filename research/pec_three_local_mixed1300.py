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
O=P('test-results/v077-pec-local-mixed1300');O.mkdir(parents=True,exist_ok=True)
a=.000625;X,d=readpose(a);target=('v60PecStern','v60PecClav');k,l=target;f=raw[k]['F'][936];g=raw[l]['F'][1399];assert raw[k]['pin'][f].all() and raw[l]['pin'][g].sum()==1
A=rest[k][f];B=rest[l][g];AA=d[k][f];BB=d[l][g];assert classify(A,B)[0]=='separated'and classify(AA,BB)[0]=='segment'
opts=rational_axes(A,B);rot=Rotation.from_rotvec(rv*a);p=raw[l]['pin'][g];assert any(o[2]for o in opts)
# Screen geometrically exact source support axes, transformed with existing bone.
# Small free-only clearance is a proposal, not a relaxed acceptance threshold.
trials=[];best=None;seen=set()
for gap,n,strict in opts:
 if not strict:continue
 n=rot.apply(n);key=tuple(np.round(n,12))
 if key in seen:continue
 seen.add(key);o=AA[0];pa=(AA-o)@n;pb=(BB-o)@n
 for extra in [1e-9,1e-7,1e-5,.001]:
  C=BB.copy();C[~p]-=np.maximum(pb[~p]-(pa.min()-extra),0)[:,None]*n
  q,L=classify(AA,C);movement=float(norm(C-BB).max());record={'sourceGapMm':gap,'fixedCurrentSupportMm':float(pa.min()-pb[p].max()),'freeClearanceMm':extra,'class':q,'measure':float(L)**.5,'maxMovementMm':movement}
  trials.append(record)
  if q=='separated'and movement>0 and (best is None or movement<best[0]):best=(movement,C,record)
print('MIXED_TARGET_SEARCH',json.dumps({'axes':len(seen),'trials':trials,'best':best[2]if best else None}),flush=True)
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
assert classify(D[k][f],D[l][g])[0]=='separated'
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
f0=O/'localized-diagnostic.npz';np.savez_compressed(f0,coordinatesMm=Z,offset=off,a=a);rec['artifactSHA']=H(f0.read_bytes())
print('MIXED_LOCAL_RESULT',json.dumps(rec),flush=True);(O/'receipt.json').write_text(json.dumps({'trials':trials,'result':rec,'releaseReady':False},indent=2))
