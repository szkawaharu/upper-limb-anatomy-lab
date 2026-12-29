"""Conservative risk reserve across 88–90 degrees. Add a time-linear correction zero at 90, with fixed source supports and common coordinates; preserve the C1 join at 89. Both intervals must be rechecked, and 90 geometry remains exact.
Linear inequalities at selected knots, exact Float32 all 33 sampled knots;
not a proof of between-knot shape, muscle/bone continuity, or release."""
from pathlib import Path
import numpy as np,json,time,sys
from scipy.spatial.transform import Rotation
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
r=Path(__file__).parent;oldr=r.parent/'recover0030';S=.00555;N=lambda a:np.linalg.norm(a,axis=-1);f32=lambda a:(a*S).astype('<f4').astype(float)/S
P=np.load(oldr/'start0030.npz');d=json.load(open(r.parent/'recover2330/native-source-supports2330.json'));rigs={a['elev']:a['bones']for a in json.load(open(oldr/'rig/p87-90-native0030.json'))['rows']};w=np.load(oldr/'parametric-pose90-linear-basis0030.npz');W=w['W'];fi=w['fixed'];K=(0,7,8,9);G={};off=0;allX=[];allY=[];owners=[];fixedGlobal=[]
for k in K:
 q=np.load(r.parent/f'recover2030/lat90-sheet{k}-recovered2030.npz');X=q['X'];Y=P[f'positions{k}'];F=q['F'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);x=f32(X);L=N(x[E[:,1]]-x[E[:,0]]);A=N(np.cross(x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]]));v=x[F]-x.mean(0);vol=float(np.einsum('ij,ij->i',v[:,0],np.cross(v[:,1],v[:,2])).sum()/6);s=d['sheet'][str(k)];pin=np.zeros(len(X),bool);pin[np.array(s['fixed']+d['coincidentSourceCoordinates'].get(str(k),[]),int)]=True
 G[k]=dict(x=X,y=Y,f=F,e=E,L=L,A=A,vol=vol,off=off,pin=pin);owners.extend(s['owners']);fixedGlobal.extend(np.array(s['fixed'],int)+off);allX.append(X);allY.append(Y);off+=len(X)
X=np.concatenate(allX);Y=np.concatenate(allY);ow=np.asarray(owners,int);assert np.array_equal(fi,np.array(fixedGlobal,int));assert len(fi)==877
i0=np.array(d['coincidentSourceCoordinates']['0']);i9=np.array(d['coincidentSourceCoordinates']['9'])+G[9]['off'];assert np.array_equal(Y[i0],Y[i9]);names=['scapula','humerus'];center=[np.array(rigs[90][n]['rest'])/S for n in names]
def coeff(a):
 C=np.zeros((8,3));T=X[fi].copy()
 for j,n in enumerate(names):
  m=ow==j+1;b=rigs[a][n];b0=rigs[90][n];Ra=Rotation.from_quat(b['q']).as_matrix();R0=Rotation.from_quat(b0['q']).as_matrix();c=center[j];rest=np.asarray(b['rest'])/S;p=np.asarray(b['p'])/S;p0=np.asarray(b0['p'])/S
  C[4*j]=Ra@(c-rest)+p-p0;C[4*j+1:4*j+4]=(Ra-R0).T;T[m]=Rotation.from_quat(b['q']).apply(X[fi[m]]-rest)+p
 return C,T
old=np.load(oldr/'continuous-velocity0030.npz');res=np.load(oldr/'reserve3-correction0030.npz');S0=np.zeros_like(Y);D0=np.zeros_like(Y);D0[old['index']]=old['velocity'];S0[res['index']]=res['static'];D1=np.zeros_like(Y);D1[res['index']]=res['velocity'];ex=np.load(oldr/'extension2-quadratic0030.npz');E2=np.zeros_like(Y);E2[ex['index']]=ex['velocity'];extra=np.load(oldr/'extension3-delta-quadratic0030.npz');E3=np.zeros_like(Y);E3[extra['index']]=extra['velocity'];angles=sorted([a for a in rigs if 88<=a<=90],reverse=True);V0=[]
for a in angles:
 C,T=coeff(a);Z=Y+W@C+(90-a)*D0;Z[fi]=T;Z=Z+S0+(90-a)*D1 +max(0,89-a)**2*E2+max(0,89-a)**2*E3;assert np.array_equal(Z[i0],Z[i9]);V0.append(Z)
assert all(np.array_equal(V0[angles.index(89)][g['off']:g['off']+len(g['x'])],np.load(oldr/'reserve3-89-endpoint0030.npz')[f'positions{k}']) for k,g in G.items())
def ratios(k,z):
 g=G[k];f=g['f'];e=g['e'];z=f32(z);t=z[f];return N(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]))/g['A'],N(z[e[:,1]]-z[e[:,0]])/g['L']
# Risk set from both upper and lower numerical interval failures, plus incident neighbors.
risk=json.load(open(oldr/'analytic-extension3_0030.json'))['rows']
margin=.003
# Exact Float32 base violations union across all knots.
baseline={}
for k,g in G.items():
 a=g['off'];b=a+len(g['x']);f=g['f'];e=g['e'];badF=set();badE=set();base=[]
 for Z in V0:
  af,ae=ratios(k,Z[a:b]);bf=np.flatnonzero((af<.5)|(af>2));be=np.flatnonzero((ae<.5)|(ae>2));badF.update(bf);badE.update(be);base.append((bf,be))
 rf=np.array(sorted({j for row in risk if row['sheet']==k for j in row['unresolvedFaceIDs']}),int);re=np.array(sorted({j for row in risk if row['sheet']==k for j in row['unresolvedEdgeIDs']}),int)
 seeds=np.unique(np.r_[f[np.array(sorted(badF),int)].ravel(),e[np.array(sorted(badE),int)].ravel(),f[rf].ravel(),e[re].ravel()]);rf=np.flatnonzero(np.isin(f,seeds).any(1));re=np.flatnonzero(np.isin(e,seeds).any(1))
 seeds=np.unique(np.r_[f[rf].ravel(),e[re].ravel()]);active=np.zeros(len(g['x']),bool);active[seeds]=True
 for _ in range(2):active[e[active[e].any(1)].ravel()]=True
 active&=~g['pin'];free=np.flatnonzero(active);face=np.flatnonzero(active[f].any(1));edge=np.flatnonzero(active[e].any(1));assert all(np.isin(x,face).all()and np.isin(y,edge).all() for x,y in base)
 g.update(free=free,face=face,edge=edge,rf=rf,re=re);baseline[k]=base;print('BASE',k,'union faces',len(badF),'edges',len(badE),'free',len(free),'affected',len(face),len(edge),'total',sum(len(a)+len(b)for a,b in base),flush=True)
# Correct sampled local ratios with time-linear velocity. Outside affected sets
# exact base vertices/triangles remain; all initial violations are within them.
D=np.zeros_like(Y);hist=[];baseVol={};basePart={}
def signed_volume(t):
 return np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6
for ia,V in enumerate(V0):
 for k,g in G.items():
  a=g['off'];b=a+len(g['x']);z=f32(V[a:b]);c=g['x'].mean(0);baseVol[ia,k]=signed_volume(z[g['f']]-c);basePart[ia,k]=signed_volume(z[g['f'][g['face']]]-c)

def geom(Din):
 rows=[]
 for ia,(a,V) in enumerate(zip(angles,V0)):
  row=dict(angle=a,sheets=[]);t=90-a
  for k,g in G.items():
   s=g['off'];u=s+len(g['x']);f=g['f'][g['face']];e=g['e'][g['edge']];z=f32(V[s:u]+t*Din[s:u]);T=z[f];ar=N(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]))/g['A'][g['face']];er=N(z[e[:,1]]-z[e[:,0]])/g['L'][g['edge']];badA=int(((ar<.5)|(ar>2)).sum());badE=int(((er<.5)|(er>2)).sum());vol=float((baseVol[ia,k]+signed_volume(z[f]-g['x'].mean(0))-basePart[ia,k])/g['vol']);rm=np.isin(g['face'],g['rf']);em=np.isin(g['edge'],g['re']);m=margin*min(1,2*t)
   miss=int(((ar[rm]<.5+m)|(ar[rm]>2-m)).sum()+((er[em]<.5+m)|(er[em]>2-m)).sum());rx=float(np.maximum(.5+m-ar[rm],0).sum()+np.maximum(ar[rm]-(2-m),0).sum()+np.maximum(.5+m-er[em],0).sum()+np.maximum(er[em]-(2-m),0).sum())
   row['sheets'].append(dict(sheet=k,areaBad=badA,edgeBad=badE,volumeRatio=vol,reserveMissing=miss,reserveExcess=rx,excess=float(np.maximum(.5-ar,0).sum()+np.maximum(ar-2,0).sum()+np.maximum(.5-er,0).sum()+np.maximum(er-2,0).sum())))
  rows.append(row)
 return rows
baseRows=geom(D)
def score(rows):return sum(v['areaBad']+v['edgeBad']+int(v['volumeRatio']<.95 or v['volumeRatio']>1.05)for r in rows for v in r['sheets']),sum(v['reserveMissing']for r in rows for v in r['sheets']),sum(v['reserveExcess']for r in rows for v in r['sheets'])
print('BASE SCORE',score(baseRows),flush=True)
# First LP from all 33 sampled poses, one velocity vector per free vertex.
for it in range(6):
 current=geom(D);old=score(current)
 if old[:2]==(0,0):break
 newD=D.copy()
 for k,g in G.items():
  if not len(g['free']):continue
  s=g['off'];u=s+len(g['x']);f=g['f'][g['face']];e=g['e'][g['edge']];mp=np.full(len(g['x']),-1,int);mp[g['free']]=np.arange(len(g['free']));nv=3*len(g['free']);rr=[];cc=[];vv=[];lim=[]
  def add(ids,grad,limit):
   row=len(lim);used=False
   for v,a in zip(ids,grad):
    p=mp[v]
    if p<0:continue
    for z,l in enumerate(a):
     if l:rr.append(row);cc.append(3*p+z);vv.append(float(l));used=True
   if used:lim.append(float(limit))
  for ia,(a,V) in enumerate(zip(angles,V0)):
   t=90-a
   if t==0:continue
   Z=f32(V[s:u]+t*D[s:u]);T=Z[f];cr=np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]);ar=N(cr)/g['A'][g['face']];nn=cr/N(cr)[:,None];grad=np.stack([np.cross(T[:,1]-T[:,2],nn),np.cross(T[:,2]-T[:,0],nn),np.cross(T[:,0]-T[:,1],nn)],1)/g['A'][g['face'],None,None]
   # A tiny margin scaled with t; at t=0 existing geometry is untouched.
   rm=np.isin(g['face'],g['rf']);em=np.isin(g['edge'],g['re'])
   for ff,v0,d0,riskf in zip(f,ar,grad,rm):
    if riskf or v0<.55 or v0>1.95:
     m=(margin+.0002)*min(1,2*t) if riskf else .0001*t;add(ff,t*d0,2-m-v0);add(ff,-t*d0,v0-.5-m)
   ev=Z[e[:,1]]-Z[e[:,0]];er=N(ev)/g['L'][g['edge']];eg=ev/N(ev)[:,None]/g['L'][g['edge'],None]
   for ee,v0,d0,riske in zip(e,er,eg,em):
    if riske or v0<.55 or v0>1.95:
     m=(margin+.0002)*min(1,2*t) if riske else .0001*t;add(ee,t*np.stack([-d0,d0]),2-m-v0);add(ee,-t*np.stack([-d0,d0]),v0-.5-m)
   tt=Z[f]-g['x'].mean(0);vr=float((baseVol[ia,k]+signed_volume(tt)-basePart[ia,k])/g['vol'])
   if vr<.954 or vr>1.046:
    vg=np.zeros_like(Z)
    for jj in range(3):np.add.at(vg,f[:,jj],np.cross(tt[:,(jj+1)%3],tt[:,(jj+2)%3])/6/g['vol'])
    idx=g['free'];add(idx,t*vg[idx],1.0499-vr);add(idx,-t*vg[idx],vr-.95015)

  # Minimize velocity correction and local differential; exact verification follows.
  nr=len(lim);nvar=2*nv+nr
  for j in range(nr):rr.append(j);cc.append(2*nv+j);vv.append(-1.)
  for j in range(nv):
   for sign in [1,-1]:rr.extend([len(lim)]*2);cc.extend([j,nv+j]);vv.extend([sign,-1]);lim.append(0.)
  M=coo_matrix((vv,(rr,cc)),shape=(len(lim),nvar)).tocsr();sol=linprog(np.r_[np.zeros(nv),np.ones(nv)*.05,np.ones(nr)*1000],A_ub=M,b_ub=np.array(lim),bounds=[(-.025,.025)]*nv+[(0,None)]*nv+[(0,None)]*nr,method='highs',options={'time_limit':45})
  print('LP',it,k,len(lim),sol.message,flush=True)
  if sol.success:newD[s+g['free']]+=sol.x[:nv].reshape(-1,3)
 cand=[]
 for frac in [1.,.75,.5,.25,.125]:
  U=D+frac*(newD-D);z=geom(U);sc=score(z);cand.append((sc,frac,U,z))
 sc,frac,U,z=min(cand,key=lambda a:a[0]);print('STEP',it,'before',old,'after',sc,'fraction',frac,'maxVelocityMmPerDeg',float(N(U).max()),flush=True)
 if sc>=old:break
 D=U;hist.append(dict(iteration=it,fraction=frac,score=sc,maxVelocityMmPerDeg=float(N(D).max())))
 (r/'reserve4-metric0100.json').write_text(json.dumps(dict(scope=__doc__,baseline=baseRows,history=hist,current=z,releaseReady=False),indent=2))
 if sc[:2]==(0,0):break
assert (D[fi]==0).all()and (D[i0]==0).all()and (D[i9]==0).all()
end=geom(D);print('FINAL',score(end),'maxVelocity',float(N(D).max()),flush=True)
for a in [88,89,90]:
 Z=V0[angles.index(a)]+(90-a)*D;out={f'positions{k}':Z[g['off']:g['off']+len(g['x'])]for k,g in G.items()}
 np.savez_compressed(r/f'reserve4-{a}-endpoint0100.npz',**out)
ids=np.flatnonzero(N(D)>0);np.savez_compressed(r/'reserve4-linear-delta0100.npz',index=ids,velocity=D[ids])
(r/'reserve4-metric0100.json').write_text(json.dumps(dict(scope=__doc__,baseline=baseRows,history=hist,current=end,releaseReady=False),indent=2))
