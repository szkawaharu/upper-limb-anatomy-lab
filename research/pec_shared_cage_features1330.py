"""Prototype shared external interpolation cage with exact original hard support
vertices and regular background nodes. Test orientation and hard-feature
interpolation, not a conforming skin or material release. Original fixed
vertices never change; exact fixed face conformity is checked separately.
"""
from pathlib import Path as P
import numpy as np,json,time
from scipy.spatial import Delaunay,QhullError
R=P('research')
s=(R/'pec_three_early_stage1200.py').read_text();ns={'__name__':'field'}
exec(compile(s[:s.index("src=(R/")],'original field','exec'),ns)
exec(compile(s[s.index('def advance('):s.index('def combine(')],'original advance','exec'),ns)
O=P('test-results/v077-pec-cage-features1330');O.mkdir(parents=True,exist_ok=True)
sets=ns['sets'];V=np.concatenate([z['V']for z in sets]);lo=V.min(0)-15;hi=V.max(0)+15
p0=np.unique(np.concatenate([ns['S0'].P.reshape(-1,3),ns['S0'].P.mean(1)]),axis=0);p1=np.unique(np.concatenate([ns['S1'].P.reshape(-1,3),ns['S1'].P.mean(1)]),axis=0)
assert not set(map(tuple,p0))&set(map(tuple,p1))
fixedFeatures=[]
for flag,S in [('p0',ns['S0']),('p1',ns['S1'])]:
 X=np.concatenate([S.P.reshape(-1,3),S.P.mean(1)]);fixedFeatures.append((flag,np.unique(X,axis=0)))
def det(A,E):return np.linalg.det(np.stack([A[E[:,i]]-A[E[:,0]]for i in (1,2,3)],axis=2))
def interp(tr,V,X):
 ix=tr.find_simplex(X);assert (ix>=0).all()
 m=tr.transform[ix];T=np.einsum('nij,nj->ni',m[:,:3],X-m[:,3]);w=np.column_stack([T,1-T.sum(1)]);return np.einsum('ni,nij->nj',w,V[tr.simplices[ix]])
schedule=[.00025,.000625,.00125,.0025,.005,.01,.02]
out=[];rng=np.random.default_rng(1330)
# Distinct independent original-feature samples not used as cage input.
extra=[]
for flag,S in [('p0',ns['S0']),('p1',ns['S1'])]:
 P0=S.P;X=np.concatenate([(3*P0[:,0]+P0[:,1])/4,(P0[:,0]+3*P0[:,1])/4,(2*P0[:,0]+P0[:,1]+P0[:,2])/4]);X=np.unique(X,axis=0);X=X[rng.choice(len(X),min(4000,len(X)),replace=False)];extra.append((flag+'Quarter',X))
fixedFeatures+=extra
for spacing in [12.]:
 axes=[np.linspace(a,b,int(np.ceil((b-a)/spacing))+1)for a,b in zip(lo,hi)];grid=np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1).reshape(-1,3)
 # Jitter only synthetic free grid points, not original source features.
 grid+=rng.uniform(-.05,.05,grid.shape)*spacing;U=np.unique(np.vstack([grid,p0,p1]),axis=0)
 P0=np.isin(U[:,0],p0[:,0]) # initial cheap filter only; exact membership below
 zero=set(map(tuple,p0));one=set(map(tuple,p1));P0=np.array([tuple(v)in zero for v in U]);P1=np.array([tuple(v)in one for v in U]);free=~(P0|P1)
 t=time.monotonic()
 try: tr=Delaunay(U,qhull_options='Qbb Qc Qz Q12')
 except QhullError as e:out.append({'spacing':spacing,'failure':str(e)[:1000]});continue
 E=tr.simplices;de=det(U,E);used=np.unique(E);invalid=de==0;affineValid=np.isfinite(tr.transform).all((1,2))
 info={'spacingMm':spacing,'vertices':len(U),'background':int(free.sum()),'p0':int(P0.sum()),'p1':int(P1.sum()),'elements':len(E),'missingVertices':len(U)-len(used),'zeroSourceDet':int(invalid.sum()),'invalidAffine':int((~affineValid).sum()),'meshSeconds':time.monotonic()-t,'poses':[]}
 print('CAGE_MESH',json.dumps(info),flush=True)
 Y=U[free].copy();last=0.
 for a in schedule:
  n=max(1,int(np.ceil((a-last)/.0025)))*2;Y=ns['advance'](Y,last,a,n);last=a
  if a not in [.000625,.0025,.02]:continue
  Z=U.copy();Z[free]=Y;Z[P0]=U[P0];Z[P1]=ns['rigid'](U[P1],a)
  J=det(Z,E)[~invalid]/de[~invalid];row={'a':a,'nonpositive':int((J<=0).sum()),'bandOut':int(((J<.5)|(J>2)).sum()),'negativeRestVolumeMm3':float((abs(de[~invalid][J<=0])/6).sum()),'fixedFeatureErrors':[]}
  for flag,pts in fixedFeatures:
   ix=tr.find_simplex(pts);valid=(ix>=0)&affineValid[np.maximum(ix,0)];Q=interp(tr,Z,pts[valid]);target=pts[valid]if flag.startswith('p0')else ns['rigid'](pts[valid],a);err=np.linalg.norm(Q-target,axis=1)
   row['fixedFeatureErrors'].append({'flag':flag,'total':len(pts),'located':int(valid.sum()),'maxMm':float(err.max())if len(err)else None,'p95Mm':float(np.quantile(err,.95))if len(err)else None,'within1e-8':int((err<=1e-8).sum())})
  info['poses'].append(row);print('CAGE_POSE',json.dumps({'spacingMm':spacing,**row}),flush=True)
 out.append(info);(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
