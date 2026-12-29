"""Greedy actual-child-tested conforming bisection of internal material edges at a stored diagnostic
parameter, motivated by sampled continuum Jacobian. Keep every original
surface triangle and posed boundary vertex exactly unchanged. Newly inserted
internal midpoints follow the very same original shared field; no new pins.
A positive refined mesh does not waive prior source/contact/physical checks.
"""
from pathlib import Path as P
import numpy as np,json
R=P('research')
src=(R/'pec_three_early_stage1200.py').read_text();ns={'__name__':'field'}
exec(compile(src[:src.index("src=(R/")],'original field','exec'),ns)
exec(compile(src[src.index('def advance('):src.index('def combine(')],'original advance','exec'),ns)
O=P('test-results/v077-pec-adaptive-greedy1330');O.mkdir(parents=True,exist_ok=True)
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
A=folder('pecraw1130');E0=folder('early1200');names=['v60PecStern','v60PecAbd','v60PecClav']
raw={};mats={}
for k in names:
 q=np.load(A/k/'source-raw-and-lift.npz');raw[k]=q['positionsMm']
 if k=='v60PecAbd':t=np.load(A/k/'component0-exact-tets.npz')
 else:t=np.load(next(P('/tmp/'+('stern'if k=='v60PecStern'else'clav')+'-tets1130').rglob('quality-exact-tets.npz')))
 mats[k]=t
off=np.cumsum([0]+[len(raw[k])for k in names]+[len(mats[k]['nodesMm'])for k in names])
schedule=[.00025,.000625,.00125,.0025,.005,.01,.02,.04,.08,.12]
def integrate(V,a):
 U=V.copy();last=0.
 for t in schedule:
  n=max(1,int(np.ceil((t-last)/.0025)))*2;U=ns['advance'](U,last,t,n);last=t
  if t==a:return U
 raise ValueError(a)
def det(V,E):return np.linalg.det(np.stack([V[E[:,j]]-V[E[:,0]]for j in (1,2,3)],axis=2))
def boundary(E):
 f=np.sort(E[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1);u,c=np.unique(f,axis=0,return_counts=True);assert c.max()<=2;return u[c==1]
def edge_set(F):
 return set(map(tuple,np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)))
ED=np.array([[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]])
out=[]
for a in [.02,.12]:
 z=np.load(E0/f'diagnostic-a{a:g}.npz');assert np.array_equal(z['offset'],off);contexts=[]
 for i,k in enumerate(names):
  q=mats[k];contexts.append(('original',k,q['nodesMm'],q['elements'].astype(int),z['coordinatesMm'][off[3+i]:off[4+i]]))
 if a==.12:
  Q=folder('seed1300');q=np.load(Q/'quality'/'rest.npz');p=np.load(Q/'quality'/f'pose-a{a:g}.npz');contexts.append(('quality','v60PecAbd',q['nodesMm'],q['elements'].astype(int),p['nodesMm']))
 for kind,k,V0,E,Y0 in contexts:
  V=V0.copy();Y=Y0.copy();E=E.copy();d0=det(V,E);assert np.all(d0>0);total=d0.sum();F0=boundary(E);B0=np.unique(F0);BE=edge_set(F0);lineage=np.arange(len(E));J0=det(Y,E)/d0;bad0=J0<=0
  info={'a':a,'kind':kind,'id':k,'originalElements':len(E),'boundaryFaces':len(F0),'rounds':[]}
  for step in range(6):
   d=det(V,E);assert (d>0).all();J=det(Y,E)/d;bad=J<=0
   row={'round':step,'elements':len(E),'vertices':len(V),'nonpositive':int(bad.sum()),'bandOut':int(((J<.5)|(J>2)).sum()),'negativeRestVolumeMm3':float(d[bad].sum()/6),'newInvertedOriginalLineage':int(len(np.unique(lineage[bad&~bad0[lineage]]))),'sourceVolumeDifferenceMm3':float((d.sum()-total)/6),'sourceBoundaryExact':bool(np.array_equal(boundary(E),F0)),'posedBoundaryExact':bool(np.array_equal(Y[B0],Y0[B0])),'originalVerticesExact':bool(np.array_equal(V[:len(V0)],V0)and np.array_equal(Y[:len(Y0)],Y0))}
   info['rounds'].append(row);print('INTERIOR_REFINE',json.dumps({'a':a,'kind':kind,'id':k,**row}),flush=True)
   assert row['sourceBoundaryExact'] and row['posedBoundaryExact']and row['originalVerticesExact'] and abs(row['sourceVolumeDifferenceMm3'])<1e-6
   targets=(J<=0)if bad.any() else ((J<.5)|(J>2))
   if not targets.any()or step==5:break
   # Evaluate each possible internal edge, not just the longest. Reject a
   # prospective star split if any previously positive parent produces a
   # nonpositive child, or aggregate band-out count increases.
   candidates=set();blocked=0
   for i in np.flatnonzero(targets):
    opts=[tuple(sorted(e))for e in E[i][ED]if tuple(sorted(e))not in BE]
    if not opts:blocked+=1;continue
    candidates.update(opts)
   row['candidateEdges']=len(candidates);row['blockedAllBoundaryEdges']=blocked
   if not candidates:break
   edges=sorted(candidates)
   if len(edges)>1500:row['stop']='bounded work';break
   U=np.array([(V[i]+V[j])/2 for i,j in edges]);mapped=integrate(U,a);scores=[]
   for edge,vnew,ynew in zip(edges,U,mapped):
    i,j=edge;ix=np.flatnonzero((E==i).any(1)&(E==j).any(1))
    if not len(ix):continue
    old=E[ix];source=V[old];posed=Y[old];maskI=(old==i);maskJ=(old==j)
    # Direct geometric child determinant evaluation avoids rebuilding arrays for each trial.
    S1=source.copy();S2=source.copy();P1=posed.copy();P2=posed.copy()
    S1[maskI]=vnew;P1[maskI]=ynew;S2[maskJ]=vnew;P2[maskJ]=ynew
    def sd(A):return np.linalg.det(np.stack([A[:,z]-A[:,0]for z in (1,2,3)],axis=2))
    d1=sd(S1);d2=sd(S2)
    if (d1<=0).any()or(d2<=0).any():continue
    j1=sd(P1)/d1;j2=sd(P2)/d2;jo=J[ix]
    nold=(jo<=0);n1=(j1<=0);n2=(j2<=0);bo=(jo<.5)|(jo>2);b1=(j1<.5)|(j1>2);b2=(j2<.5)|(j2>2)
    dn=int(n1.sum()+n2.sum()-nold.sum());db=int(b1.sum()+b2.sum()-bo.sum());dv=float((d1[n1].sum()+d2[n2].sum()-d[ix][nold].sum())/6)
    if ((n1|n2)&~nold).any() or dn>0 or db>0:continue
    if not (dn<0 or db<0 or dv<-1e-12):continue
    scores.append(((dn,db,dv),edge,vnew,ynew,ix))
   row['nonworseningCandidates']=len(scores)
   used=set();accepted=0
   for score,(i,j),vnew,ynew,oldix in sorted(scores,key=lambda z:z[0]):
    if any(int(x)in used for x in oldix):continue
    ix=np.flatnonzero((E==i).any(1)&(E==j).any(1))
    if not np.array_equal(ix,oldix):continue
    old=E[ix];lin=lineage[ix];m=len(V);V=np.vstack([V,vnew]);Y=np.vstack([Y,ynew])
    x=old.copy();w=old.copy();x[x==i]=m;w[w==j]=m
    E[ix]=x;E=np.vstack([E,w]);lineage=np.r_[lineage,lin];used.update(map(int,ix));accepted+=1
   row['acceptedIndependentStars']=accepted;print('GREEDY_REFINE_CHOICE',json.dumps({'a':a,'kind':kind,'id':k,'round':step,'candidateEdges':len(edges),'nonworseningCandidates':len(scores),'acceptedIndependentStars':accepted}),flush=True)
   if not accepted:break
   assert np.array_equal(boundary(E),F0)
  out.append(info);(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
