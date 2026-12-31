"""Look for unavoidable source-relative point penetration under current
existing frozen proxy/pin equations, without moving any owners.
A ball inside material AND a fully determined tetra provably persists
under the present piecewise affine model. This is a sufficient local
witness only, not an anatomy claim, and no witness does not prove feasible."""
from pathlib import Path
import numpy as np,sys,json,importlib.util,itertools
def load(n,f):
 s=importlib.util.spec_from_file_location(n,f);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
p=load('pin','research/20261231-1000/component-grid-pin1000.py');g=p.g;nd=load('nd','research/20261231-1330/native-depth1330.py')
O=Path('../grid1300');L=Path('../grid1200');P=O/'serratus';Z=np.load(O/'serratus-canonical-chart-h12.npz');S=np.fromfile(P/'canonicalSourceMm.bin','<f8').reshape(-1,3);SF=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);static=np.fromfile(P/'proxyStatic.bin','u1').astype(bool)
X=g.X;F=g.F;h=12.;node=np.indices(tuple(Z['n'])).reshape(3,-1).T*h+Z['lo'];mask=np.zeros(len(node),bool);mask[Z['staticNodes']]=True;assert np.array_equal(Z['field'][mask],node[mask]);rig=g.rigs[90]
def tetplane_distance(x,Q):
 # Four oriented triangle planes; distance from interior to boundary.
 q=np.empty((len(Q),4));inside=np.ones(len(Q),bool)
 for i in range(4):
  a,b,c=Q[:,[j for j in range(4)if j!=i]].transpose(1,0,2);n=np.cross(b-a,c-a);nn=np.linalg.norm(n,axis=1);n/=nn[:,None];sign=np.sign(np.einsum('ij,ij->i',n,Q[:,i]-a));d=np.einsum('ij,ij->i',n,x-a)*sign;q[:,i]=d
  inside&=d>=-1e-10
 return inside,q.min(1)
def forward(mode):
 take=g.owners!=1 if mode=='slide' else np.ones(len(g.ids),bool);ids=g.ids[take];own=g.owners[take];a=X[ids];b=np.empty_like(a)
 for owner in [0,1,2]:b[own==owner]=g.transform(a[own==owner],owner,rig)
 with nd.Mesh(S,SF) as ser:
  d0,*_=ser.query(a);d1,*_=ser.query(b)
 sel=np.flatnonzero(np.all((b>=node.min(0))&(b<=node.max(0)),axis=1));j,w=g.weights(b[sel],Z['lo'],Z['n'],h)
 full=mask[j].all(1);j=j[full];sel=sel[full];ins,rad=tetplane_distance(b[sel],node[j]);assert ins.all()
 dep=np.maximum(-d1[sel],0);bound=np.minimum(dep,np.maximum(rad,0));added=bound-np.maximum(-d0[sel],0);bad=added>.100001;rows=[{'rawLATpin':int(ids[k]),'owner':int(own[k]),'sourceReserveMm':float(max(-d0[k],0)),'targetDepthInSourceMm':float(max(-d1[k],0)),'tetBoundaryDistanceMm':float(r0),'guaranteedAdditionalDepthLowerBoundMm':float(x),'tetNodes':v.tolist()}for k,r0,x,v in zip(sel[bad],rad[bad],added[bad],j[bad])]
 return {'mode':mode,'pins':len(ids),'targetWithinFullyStaticSerratusTet':len(sel),'pinsInsideStaticMaterialSource':int((dep>.1).sum()),'unavoidableWitnessCount':len(rows),'maxLowerBoundMm':float(added.max(initial=0)),'witnesses':rows}
def reverse(mode):
 # Mandatory nodes from the existing equality row-space: e_j lies in its
 # span if squared residual is zero to numerical tolerance. Treat as
 # numerical sufficient test only; exact rank witness would be required
 # before claiming a formal contradiction. The already exact fixed pins
 # are unchanged. Determine fully fixed tetra map; query static raw
 # serratus points lying inside mapped tetra, then test inverse source
 # material inclusion and radius lower bound.
 origgrp=g.grp.copy();g.grp=np.zeros_like(g.grp)
 lo,n,nod,ix,pin,po,support,V,d,info=p.constraint(0,mode,h,(0,0,0),90);g.grp=origgrp
 score=np.sum(V*V,axis=0);mandatory=support[score>1-1e-12];value=(V.T@d)[score>1-1e-12];Y=nod.copy();Y[mandatory]=value;locked=np.zeros(len(nod),bool);locked[mandatory]=True
 st=np.array([n[1]*n[2],n[2],1]);C=np.indices(tuple(n-1)).reshape(3,-1).T;start=C@st;tets=[]
 for perm in itertools.permutations(range(3)):
  z=[start,start+st[perm[0]],start+st[perm[0]]+st[perm[1]],start+st.sum()];a=np.stack(z,1);tets.append(a[locked[a].all(1)])
 tets=np.concatenate(tets)if len(tets)else np.empty((0,4),int);Q=S[static];ids=np.flatnonzero(static)
 # independent true original LAT mesh winding, same positive material convention.
 with nd.Mesh(X,F)as lat:
  d0,*_=lat.query(Q);rows=[];anyinside=set();allinside=set()
  for tet in tets:
   A=nod[tet];B=Y[tet];D=(B[1:]-B[0]).T
   if abs(np.linalg.det(D))<1e-9:continue
   sel=np.flatnonzero(np.all((Q>=B.min(0))&(Q<=B.max(0)),axis=1))
   if not len(sel):continue
   r=np.linalg.solve(D,(Q[sel]-B[0]).T).T;w=np.c_[1-r.sum(1),r];inside=(w>=0).all(1);sel=sel[inside];w=w[inside]
   if not len(sel):continue
   u=w@A;d1,*_=lat.query(u);ins,rad=tetplane_distance(Q[sel],np.repeat(B[None],len(sel),axis=0));assert ins.all()
   a=np.linalg.svd(D@np.linalg.inv((A[1:]-A[0]).T),compute_uv=False)[-1];dep=np.maximum(-d1,0)*a;bound=np.minimum(dep,np.maximum(rad,0));added=bound-np.maximum(-d0[sel],0)
   anyinside.update(sel.tolist());allinside.update(sel[dep>.1].tolist());bad=added>.100001
   rows.extend({'rawSerratusProxy':int(ids[k]),'sourceReserveMm':float(max(-d0[k],0)),'rigidTetSourceDepthLowerBoundMm':float(dd),'tetBoundaryDistanceMm':float(rr),'guaranteedAdditionalDepthLowerBoundMm':float(x),'tetNodes':tet.tolist()}for k,dd,rr,x in zip(sel[bad],dep[bad],rad[bad],added[bad]))
 return {'mode':mode,'staticSerratusRaw':int(static.sum()),'numericallyDeterminedLATNodes':len(mandatory),'fullyDeterminedLATTets':len(tets),'rawStaticPointsInsideMappedTet':len(anyinside),'insideMaterial':len(allinside),'unavoidableWitnessCount':len(set(x['rawSerratusProxy']for x in rows)),'maxLowerBoundMm':max([x['guaranteedAdditionalDepthLowerBoundMm']for x in rows],default=0),'witnesses':rows}
out={'scope':__doc__,'forward':[],'reverse':[],'releaseReady':False}
for m in ['fixed','slide']:
 a=forward(m);out['forward'].append(a);print({k:v for k,v in a.items()if k!='witnesses'},flush=True)
 b=reverse(m);out['reverse'].append(b);print({k:v for k,v in b.items()if k!='witnesses'},flush=True)
Path('../grid1330/frozen-conflict1330.json').write_text(json.dumps(out,indent=2))
