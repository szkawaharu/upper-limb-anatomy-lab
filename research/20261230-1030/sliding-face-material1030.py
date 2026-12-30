"""Barycentric exact-atlas vertex/face contact correction for a failed
coupled research candidate. Local source metric stiffness and fixed
remaining owner/seam points. Independent exact all-bone audit required;
no result is accepted or installed."""
from pathlib import Path
import numpy as np,json,hashlib,sys,re,vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
from scipy.sparse import coo_matrix,diags,kron,eye
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
exec(Path('../../work1000/results/sliding-variant1000.py').read_text().split('def solve_part(')[0])
OUT=Path('../../work1030/results');s=S;AT=Path('/tmp/atlas0530');src=OUT/sys.argv[1];q=np.load(src);raw1=orig.copy();raw1[q['index']]=q['position'];assert np.array_equal(raw1[fix],raw[fix]);z=raw1.astype(float)/S
audit=json.load(open(src.with_name(src.stem+'-bone0730.json')));assert audit['candidateSHA']==H(src.read_bytes())and len(audit['rows'])==82
bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl'};rig=json.load(open('../results/rig-stock86-87.json'))['87'];atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
def sd(b,x,pose=True):
 q=b.back(x)if pose else x;u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(q));b.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(q),deep=False),u);return vtk_to_numpy(u).copy()
risk=set();bybone={}
for r in audit['rows']:
 ids=sorted(set(r['restRelative'].get('violationIDs',[])+r['priorPoseRelative'].get('violationIDs',[])+r['restRelative'].get('unresolvedIDs',[])+r['priorPoseRelative'].get('unresolvedIDs',[])))
 if ids:assert r['bone'] in bones;bybone[r['bone']]=np.array(ids);risk.update(ids)
active=np.zeros(len(rest),bool);active[Ffull[list(risk)].ravel()]=True
E=np.unique(np.sort(Ffull[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
# Smooth correction over shared topological neighborhood; no fixing
# released ambiguous points or crossing true geometry boundaries.
for _ in range(5):active[E[active[E].any(1)].ravel()]=True
active&=~fix&np.isin(labs,[7,8]);I=np.flatnonzero(active);mp=np.full(len(rest),-1,int);mp[I]=np.arange(len(I));n=len(I);print('risk faces',len(risk),'local movable vertices',n,flush=True)
Fids=np.flatnonzero(active[Ffull].any(1));f=Ffull[Fids];Q,ar=basis(rest,f);lengths=N(rest[f]-rest[f[:,[1,2,0]]]);asp=lengths.max(1)**2/(2*ar);w=ar*np.minimum(1,80/np.maximum(asp,1));cols=mp[np.repeat(f[:,None,:],2,axis=1).ravel()];rows=np.repeat(np.arange(len(f)*2),3);sel=cols>=0;Dg=coo_matrix((Q.ravel()[sel],(rows[sel],cols[sel])),shape=(2*len(f),n)).tocsr();K=Dg.T@diags(np.repeat(w,2))@Dg;mass=np.bincount(np.maximum(mp[f.ravel()],0),weights=np.repeat(ar/3,3)*(mp[f.ravel()]>=0),minlength=n);K=K+diags(np.maximum(.04*mass,.02));K3=kron(K,eye(3),format='csr')
# Contact samples are explicitly matched barycentric points on original
# rest, fixed posed baseline, or failed candidate. 1/8 lattice.
bary=np.array([(i/8,j/8,(8-i-j)/8)for i in range(9)for j in range(9-i)]);cr=[];cc=[];cv=[];rhs=[];meta=[]
for name,ids in bybone.items():
 fn=bones[name];data=(AT/fn).read_bytes();assert H(data)==ids0[fn[:-4]]['sha256'];b=Bone(fn,rig[name])
 # all locally affected faces; filter by candidate bone AABB expanded.
 tri=z[f];back=b.back(tri.reshape(-1,3)).reshape(-1,3,3);sel=((back.min(1)<=b.hi+2)&(back.max(1)>=b.lo-2)).all(1)
 ff=f[sel];fid=Fids[sel];print(name,'near faces',len(ff),flush=True)
 for start in range(0,len(ff),1500):
  fr=ff[start:start+1500];frid=fid[start:start+1500];newPts=np.einsum('bc,fcd->fbd',bary,z[fr]).reshape(-1,3);oldPts=np.einsum('bc,fcd->fbd',bary,cur[fr]).reshape(-1,3);restPts=np.einsum('bc,fcd->fbd',bary,rest[fr]).reshape(-1,3)
  newD=sd(b,newPts);oldD=sd(b,oldPts);restD=sd(b,restPts,False);req=np.minimum(np.maximum(oldD,restD),0);req=np.where((oldD>.05)&(restD>.05),.03,req)
  # Independent exact near constraints; sample only those close to limit
  # to avoid wasted far-field work and to guard new local overlaps.
  gap=req-newD;take=np.flatnonzero(gap>-.30)
  if not len(take):continue
  normal=b.grad(newPts[take]);good=N(normal)>.9;take=take[good];normal=normal[good]/N(normal[good])[:,None]
  face=take//len(bary);ba=bary[take%len(bary)];v=mp[fr[face]];g=gap[take];k=len(rhs)+np.arange(len(take));rhs.extend(g.tolist())
  for j in range(3):
   ok=v[:,j]>=0
   for k0 in range(3):cr.extend(k[ok].tolist());cc.extend((v[ok,j]*3+k0).tolist());cv.extend((ba[ok,j]*normal[ok,k0]).tolist())
  meta.append({'bone':name,'samples':len(take),'violations':int((g>.02).sum()),'maxDesiredCorrectionMm':float(g.max(initial=0))})
A=coo_matrix((cv,(cr,cc)),shape=(len(rhs),n*3)).tocsr();rhs=np.asarray(rhs);print('constraints',A.shape,'viol',int((rhs>.02).sum()),'max',rhs.max(),flush=True)
# Conservative linearized relative volume correction per source sheet:
# keep signed shell target volume of input candidate; no clinical claim.
VG=[]
for part in [7,8]:
 f0=Ffull[(labs[Ffull]==part).all(1)];c=z[np.unique(f0)].mean(0);t=z[f0]-c;g=np.zeros_like(z)
 for j in range(3):np.add.at(g,f0[:,j],np.cross(t[:,(j+1)%3],t[:,(j+2)%3])/6)
 a=g[I].ravel();VG.append(a/max(N(a),1e-12))
VG=np.array(VG)
# Include exact source-neighbor pair band linear constraints from latest
# sliding relative check so correction does not separate the sheets.
nr=np.load(OUT/'sliding-sheet-nearest1030.npz');sel=nr['d']<=2.;i=nr['i'][sel];j=nr['j'][sel];dist=nr['d'][sel];oldDist=N(cur[i]-cur[j]);low=np.minimum(.5*dist,oldDist);high=np.maximum(2*dist,oldDist+.025);vec=z[i]-z[j];l=N(vec);nn=vec/np.maximum(l[:,None],1e-20);select=(mp[i]>=0)|(mp[j]>=0);seli=np.flatnonzero(select)
rr=[];cc=[];vv=[];bb=[]
for q0 in seli:
 for sign,b0 in [(1,low[q0]-l[q0]),(-1,l[q0]-high[q0])]:
  k=len(bb);bb.append(b0)
  for u,sg in [(i[q0],sign),(j[q0],-sign)]:
   if mp[u]>=0:
    for ax in range(3):rr.append(k);cc.append(3*mp[u]+ax);vv.append(sg*nn[q0,ax])
C=coo_matrix((vv,(rr,cc)),shape=(len(bb),n*3)).tocsr();bb=np.asarray(bb)
print('relative local constraints',len(bb),flush=True)

# Joint material/contact solve on the same 4,465 active nodes. The source
# metric directional correction is part of objective, not a final abrupt
# per-vertex projection. Its remaining independent audit cannot be waived.
J0=jgrad(z,f,Q);w0=np.repeat(w,2);start=np.zeros(n*3);rows=[]
seed=np.load(OUT/'sliding-face-fix-1001030.npz');v0=orig.copy();v0[seed['index']]=seed['position'];start=(v0[I].astype(float)/S-z[I]).ravel()
for strength in [2.,10.,40.]:
 penalty=100.
 def fun(u):
  ku=K3@u;h=np.maximum(rhs-A@u,0);g=np.maximum(bb-C@u,0);v=VG@u
  delta=(Dg@u.reshape(-1,3)).reshape(-1,2,3).transpose(0,2,1)
  J=J0+delta;U,ss,Vt=np.linalg.svd(J,full_matrices=False);sproject=proj(ss,False,0.);error=J-(U*sproject[:,None,:])@Vt
  obj=.5*u@ku+.5*penalty*(h@h)+.5*20*(g@g)+.5*10*(v@v)+.5*strength*np.einsum('i,ijk,ijk->',w,error,error)
  jac=ku-penalty*A.T@h-20*C.T@g+10*VG.T@v+strength*(Dg.T@(w0[:,None]*error.transpose(0,2,1).reshape(-1,3))).ravel()
  return obj,jac
 sol=minimize(fun,start,jac=True,method='L-BFGS-B',bounds=[(-2.5,2.5)]*len(start),options={'maxiter':240,'ftol':1e-10,'gtol':2e-6,'maxcor':10});start=sol.x;d=sol.x.reshape(-1,3);new=raw1.copy();new[I]=((z[I]+d)*S).astype('<f4');assert np.array_equal(new[fix],raw[fix]);idx=np.flatnonzero(np.any(new!=orig,1));p=OUT/f'sliding-face-material-{strength:g}1030.npz';np.savez_compressed(p,index=idx.astype('<u4'),position=new[idx],latCount=nlat);h=np.maximum(rhs-A@sol.x,0);g=np.maximum(bb-C@sol.x,0);VV=new.astype(float)/S;subm,sm=measures(rest,VV,f,Q,ar,rest[np.unique(f)].mean(0));row={'strength':strength,'iterate':sol.nit,'solverSuccess':bool(sol.success),'maxMotionMm':float(N(d).max()),'constraintResidualOver0.02':int((h>.02).sum()),'maxResidualMm':float(h.max(initial=0)),'relativeConstraintResidualOver.01':int((g>.01).sum()),'maxRelativeResidualMm':float(g.max(initial=0)),'localShape':subm,'sha':H(p.read_bytes())};rows.append(row);print(row,flush=True)
(OUT/'sliding-face-material1030.json').write_text(json.dumps({'scope':'Joint source metric and barycentric contact diagnostic, not accepted geometry.', 'source':src.name,'sourceSHA':H(src.read_bytes()),'activeNodes':n,'constraintRows':len(rhs),'meta':meta,'rows':rows,'releaseReady':False},indent=2))
