"""Locate causes of initial local volume failures in actual pectoralis
closed main tetra materials. Interior-only correction is diagnostic, and
surface shape/contact remains unchanged. No physical-angle claim."""
from pathlib import Path as P
import numpy as np,json
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
R=P('research')
src=(R/'pec_three_early_contact2_1200.py').read_text()
exec(compile(src[:src.index('src=(R/')],'material source','exec'))
O=P('test-results/v077-three-material-localize1230');O.mkdir(parents=True,exist_ok=True)
from determinant_guard0930 import determinant_coefficients,positive_segment
out=[]
for a in [.02,.12]:
 q=np.load(EARLY_DIR/f'diagnostic-a{a:g}.npz');assert np.array_equal(q['offset'],off)
 for i,k in enumerate(names):
  m=mats[k];W=m['W'];E=m['E'];I=m['I'];X=q['coordinatesMm'][off[i+3]:off[i+4]].copy()
  d0=np.stack([W[E[:,j]]-W[E[:,0]]for j in [1,2,3]],axis=2);cond=np.linalg.cond(d0);inv=m['inv'];edge0=np.linalg.norm(W[E[:,[0,0,0,1,1,2]]]-W[E[:,[1,2,3,2,3,3]]],axis=2).max(1)
  surface=np.zeros(len(W),bool);surface[I]=True;numInterior=(~surface[E]).sum(1)
  def deformation(z):return np.stack([z[E[:,j]]-z[E[:,0]]for j in [1,2,3]],axis=2)@inv
  def stat(z):
   D=deformation(z);J=np.linalg.det(D);neg=J<=0;bad=(J<.5)|(J>2);pos=positive_segment(determinant_coefficients(deformation(W),D-deformation(W)),1.)
   return {'nonpositive':int(neg.sum()),'bandOut':int(bad.sum()),'minJ':float(J.min()),'maxJ':float(J.max()),'negativeInteriorHistogram':np.bincount(numInterior[neg],minlength=5).tolist(),'bandInteriorHistogram':np.bincount(numInterior[bad],minlength=5).tolist(),'positiveStraightFromRest':bool(pos),'negativeRestVolumeMm3':float(m['w'][neg].sum())},J
  base,J=stat(X);neg=np.flatnonzero(J<=0);bad=np.flatnonzero((J<.5)|(J>2));rows=[]
  for j in neg:
   rows.append({'tet':int(j),'boundaryNodes':int(4-numInterior[j]),'restVolumeMm3':float(m['w'][j]),'condition':float(cond[j]),'maxEdgeMm':float(edge0[j]),'J':float(J[j]),'centerMm':W[E[j]].mean(0).tolist()})
  interior=np.unique(E[neg].ravel());interior=interior[~surface[interior]]
  ring=np.unique(E[np.isin(E,interior).any(1)].ravel());free=ring[~surface[ring]]
  # If no interior variable touches inversion, no volume-only correction possible.
  trials=[]
  if len(free):
   var=np.full(len(W),-1,int);var[free]=np.arange(len(free));nd=len(free)*3;affected=np.flatnonzero(np.isin(E,free).any(1));K=E[affected]
   B0=np.concatenate([-inv[affected].sum(1)[:,None,:],inv[affected]],axis=1)
   for trust in [.003,.015,.07]:
    D=deformation(X)[affected];J0=np.linalg.det(D);C=np.stack([np.cross(D[:,:,1],D[:,:,2]),np.cross(D[:,:,2],D[:,:,0]),np.cross(D[:,:,0],D[:,:,1])],axis=2);gg=np.einsum('tij,tkj->tki',C,B0)
    rs=[];cs=[];vs=[];rhs=[]
    def row(verts,grad,b):
     r=len(rhs);rhs.append(float(b))
     for v,g in zip(verts,grad):
      if var[v]>=0:
       rs.extend([r]*3);cs.extend(range(var[v]*3,var[v]*3+3));vs.extend(g.tolist())
    # Preserve accepted local volume band. For a cell already outside, require
    # non-worsening, except inversions targeted for positive lower margin.
    for e,Jj,g in zip(K,J0,gg):
     lo=.5 if Jj>=.5 else .01 if Jj<=0 else Jj
     hi=2. if Jj<=2. else Jj
     row(e,-g,Jj-lo);row(e,g,hi-Jj)
    for j in range(nd):
     for d in [-1.,1.]:
      r=len(rhs);rhs.append(0);rs+=[r,r];cs+=[j,j+nd];vs+=[d,-1.]
    A=coo_matrix((vs,(rs,cs)),shape=(len(rhs),2*nd)).tocsr()
    sol=linprog(np.r_[np.zeros(nd),np.ones(nd)],A_ub=A,b_ub=rhs,bounds=[(-trust,trust)]*nd+[(0,trust)]*nd,method='highs',options={'time_limit':30})
    trial={'trustMm':trust,'status':int(sol.status),'message':sol.message,'variables':len(free),'affectedElements':len(affected)}
    if sol.success:
     Z=X.copy();Z[free]+=sol.x[:nd].reshape(-1,3);assert np.array_equal(Z[I],X[I])
     final,V=stat(Z);trial.update({'result':final,'maxMovementMm':float(np.linalg.norm(Z-X,axis=1).max()),'newNonpositive':int(((V<=0)&(J>0)).sum()),'newBandOut':int((((V<.5)|(V>2))&((J>=.5)&(J<=2))).sum()),'allBoundaryExact':True})
     if final['nonpositive']<base['nonpositive'] and not trial['newNonpositive'] and not trial['newBandOut']:
      f=O/f'{k}-a{a:g}-interior-diagnostic.npz';np.savez_compressed(f,nodesMm=Z);trial['file']=f.name;trial['sha256']=H(f.read_bytes());trials.append(trial);break
    trials.append(trial)
  row={'a':a,'id':k,'base':base,'negativeElements':rows,'internalVariables':len(free),'trials':trials};out.append(row);print('LOCAL_MATERIAL',json.dumps({**row,'negativeElements':rows[:8]}),flush=True)
  (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
