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
O=P('test-results/v077-pec-joint-two1300');O.mkdir(parents=True,exist_ok=True)
a=.000625;X,d=readpose(a);target=('v60PecStern','v60PecClav');k,l=target;f=raw[k]['F'][936];g=raw[l]['F'][1399];assert raw[k]['pin'][f].all() and raw[l]['pin'][g].sum()==1
A=rest[k][f];B=rest[l][g];AA=d[k][f];BB=d[l][g];assert classify(A,B)[0]=='separated'and classify(AA,BB)[0]=='segment'

# Joint correction with all free endpoints of the two affected pairs,
# tiny displacement scale prevents solver tolerance dwarfing the geometry.
f2=raw[k]['F'][935];g2=raw[l]['F'][1711];assert classify(d[k][f2],d[l][g2])[0]=='separated'
rot=Rotation.from_rotvec(rv*a)
axes1=[(gap,rot.apply(n))for gap,n,strict in rational_axes(A,B)if strict]
axes2=[(gap,n)for gap,n,strict in rational_axes(d[k][f2],d[l][g2])if strict]
verts=sorted({(name,int(i))for name,face in [(k,f),(l,g),(k,f2),(l,g2)]for i in face if not raw[name]['pin'][i]})
print('LOCAL_TWO_VARIABLES',json.dumps({'free':verts,'axisCounts':[len(axes1),len(axes2)],'fixed2':[raw[k]['pin'][f2].tolist(),raw[l]['pin'][g2].tolist()]}),flush=True)
ix={p:i for i,p in enumerate(verts)};nd=3*len(verts);scale=1e-7;trials=[];best=None
for gap1,n1 in axes1:
 for gap2,n2 in axes2:
  for clearance in [1e-12,1e-10,1e-9,1e-8]:
   rows=[];rhs=[];blocked=False
   for F,G,n in [(f,g,n1),(f2,g2,n2)]:
    o=d[k][F[0]]
    for i in F:
     for j in G:
      u=np.zeros(2*nd);v=(k,int(i));w=(l,int(j));free=v in ix or w in ix
      margin=float(((d[k][i]-o)-(d[l][j]-o))@n)
      if not free:
       if margin<0:blocked=True
       continue
      if v in ix:u[3*ix[v]:3*ix[v]+3]-=n
      if w in ix:u[3*ix[w]:3*ix[w]+3]+=n
      rows.append(u);rhs.append((margin-clearance)/scale)
   if blocked:trials.append({'clearance':clearance,'fixedOnlyBlocked':True});continue
   for j in range(nd):
    for sign in [1.,-1.]:
     u=np.zeros(2*nd);u[j]=sign;u[j+nd]=-1;rows.append(u);rhs.append(0)
   sol=linprog(np.r_[np.zeros(nd),np.ones(nd)],A_ub=np.stack(rows),b_ub=np.asarray(rhs),bounds=[(-1000,1000)]*nd+[(0,1000)]*nd,method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9,'time_limit':20})
   if not sol.success:trials.append({'clearance':clearance,'status':int(sol.status),'message':sol.message});continue
   C={name:d[name].copy()for name in names}
   for (name,i),v in zip(verts,sol.x[:nd].reshape(-1,3)):C[name][i]+=scale*v
   cl1,L=classify(C[k][f],C[l][g]);cl2,L2=classify(C[k][f2],C[l][g2]);mv=max(float(norm(C[name]-d[name]).max())for name in names)
   r={'clearanceProposalMm':clearance,'class':cl1,'class2':cl2,'measure':float(L)**.5,'measure2':float(L2)**.5,'maxMovementMm':mv,'freeChanged':sum(int((C[x]!=d[x]).any(1).sum())for x in names)};trials.append(r)
   if cl1==cl2=='separated' and mv>0 and (best is None or mv<best[0]):best=(mv,C,r)
print('JOINT_TWO_SUPPORT_SEARCH',json.dumps({'trials':trials,'best':best[2]if best else None}),flush=True)
if best is None:
 (O/'receipt.json').write_text(json.dumps({'trials':trials,'candidate':False,'releaseReady':False},indent=2));raise SystemExit(0)
Z=X.copy()
# Common exact source coordinates are moved consistently, never change a pin.
for name,i in verts:
 delta=best[1][name][i]-d[name][i];v=rest[name][i]
 if not np.any(delta):continue
 for j,b in enumerate(names):
  z=raw[b];m=mats[b];mask=(rest[b]==v).all(1)
  if (mask&z['pin']).any():raise RuntimeError('exact shared coordinate includes a hard pin')
  Z[off[j]:off[j+1]][mask]+=delta
  W=Z[off[j+3]:off[j+4]];mm=(m['W']==v).all(1);W[mm]+=delta
  W[m['I']]=Z[off[j]:off[j+1]][m['major']]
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
f0=O/'joint-two-support-diagnostic.npz';np.savez_compressed(f0,coordinatesMm=Z,offset=off,a=a);rec['artifactSHA']=H(f0.read_bytes())
print('MIXED_LOCAL_RESULT',json.dumps(rec),flush=True);(O/'receipt.json').write_text(json.dumps({'trials':trials,'result':rec,'releaseReady':False},indent=2))
