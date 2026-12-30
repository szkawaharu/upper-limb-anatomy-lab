"""Common compact cubic B-spline ambient correction of the failed
axis-twist candidate. Same field on all source sheets. True owner
coefficients held zero; exact source geometry untouched. Linearized
bone constraints and approximate divergence penalty are diagnostics;
all-bone/source-contact tests independent."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time,vtk,re
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.sparse import coo_matrix,diags,kron,eye
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
P=Path('/tmp/native-lat-field0200');D=Path('../../work1130/results');R=Path('research');AT=Path('/tmp/atlas0530');S=s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');raw0=np.fromfile(D/sys.argv[1],'<f4').reshape(-1,3);Y=raw0.astype(float)/S;h=float(sys.argv[2]);q=json.load(open(D/(sys.argv[1]+'-bone1130.json')));assert q['candidateSHA']==H(raw0.tobytes())and len(q['rows'])==82;bad={r['bone']:np.unique(r['restRelative'].get('violationIDs',[])+r['restRelative'].get('unresolvedIDs',[]))for r in q['rows']if r['restRelative']['violating']or r['restRelative']['unresolved']};ids=np.unique(F[np.unique(np.concatenate(list(bad.values())))].ravel())
lo=np.floor((Y[ids].min(0)-3*h)/h)*h;hi=np.ceil((Y[ids].max(0)+3*h)/h)*h;shape=np.rint((hi-lo)/h).astype(int)+1;ng=int(np.prod(shape));print('grid',shape,'control nodes',ng,'risk vertices',len(ids),flush=True)
offsets=np.array([(a,b,c)for a in [-1,0,1,2]for b in [-1,0,1,2]for c in [-1,0,1,2]],int)
def basis(p):
 q=(p-lo)/h;i=np.floor(q).astype(int);t=q-i;valid=((i>=1)&(i<shape-2)).all(1);w=np.stack([(1-t)**3,(3*t**3-6*t*t+4),(-3*t**3+3*t*t+3*t+1),t**3],axis=2)/6
 ix=i[:,None,:]+offsets[None];idx=np.zeros((len(p),64),int);idx[valid]=np.ravel_multi_index(ix[valid].transpose(2,0,1),tuple(shape));weight=(w[:,0,offsets[:,0]+1]*w[:,1,offsets[:,1]+1]*w[:,2,offsets[:,2]+1]);weight[~valid]=0;return idx,weight,valid
# Every coefficient in support of a true owner is identically zero.
# Boundary control layers zero for compact C2 extension.
pids,pw,valid=basis(Y[pins]);fixed=np.zeros(tuple(shape),bool)
for axis in range(3):
 q0=[slice(None)]*3;q0[axis]=slice(0,2);fixed[tuple(q0)]=True;q0[axis]=slice(-2,None);fixed[tuple(q0)]=True
fixed=fixed.ravel();fixed[pids[valid].ravel()]=True
free=np.flatnonzero(~fixed);mp=np.full(ng,-1,int);mp[free]=np.arange(len(free));n=len(free);print('free nodes',n,'protected',fixed.sum(),flush=True)
# Edge regularization and discrete divergence penalty on controls, no
# local volume assertion; exact grid derivative bound evaluated later.
E=[];strides=np.array([shape[1]*shape[2],shape[2],1]);coords=np.stack(np.unravel_index(np.arange(ng),tuple(shape)),1)
for ax in range(3):
 a=np.flatnonzero(coords[:,ax]<shape[ax]-1);E.append(np.c_[a,a+strides[ax]])
E=np.concatenate(E);sel=(mp[E]>=0).any(1);E=mp[E[sel]];rr=np.repeat(np.arange(len(E)),2);cc=E.ravel();vv=np.tile([1.,-1.],len(E));sel=cc>=0;L=coo_matrix((vv[sel],(rr[sel],cc[sel])),shape=(len(E),n)).tocsr();K=L.T@L+eye(n)*.015;K3=kron(K,eye(3),format='csr')
dr=[];dc=[];dv=[];nD=0
for i,co in enumerate(coords):
 if not ((co>0)&(co<shape-1)).all():continue
 for a in range(3):
  for j,sg in [(i+strides[a],1),(i-strides[a],-1)]:
   if mp[j]>=0:dr.append(nD);dc.append(3*mp[j]+a);dv.append(sg*.5)
 nD+=1
Div=coo_matrix((dv,(dr,dc)),shape=(nD,n*3)).tocsr()
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ai={r['id']:r for r in atlas['verified']};bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones.update({r['id']:r['file']for r in man});rig=json.load(open('../../work1100/results/rig-low-full1100.json'))['0'];ident={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
def sd(b,p,pose):
 x=b.back(p)if pose else p;u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(x));b.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(x),deep=False),u);return vtk_to_numpy(u).copy()
# Exact signed-distance constraints from candidate source paired
# vertices and face midpoints for failed and nearby static bones.
Arows=[];Acols=[];Avals=[];rhs=[];meta=[]
region=((Y>=lo+h)&(Y<=hi-h)).all(1);faces=F[region[F].any(1)];bary=np.array([[1.,0,0],[0,1.,0],[0,0,1.],[.5,.5,0],[.5,0,.5],[0,.5,.5],[1/3,1/3,1/3]])
for name,fn in bones.items():
 b=Bone(fn,rig.get(name,ident));data=(AT/fn).read_bytes();assert H(data)==ai[fn[:-4]]['sha256']
 # Sample all region vertices near this bone, and the exact implicated
 # face lattice for new penetration.
 pp=Y[region];src=X[region];q0=b.back(pp);sel=((q0>=b.lo-3)&(q0<=b.hi+3)).all(1);pp=pp[sel];src=src[sel]
 if name in bad:
  f=F[bad[name]];pp=np.r_[pp,np.einsum('bc,fcd->fbd',bary,Y[f]).reshape(-1,3)];src=np.r_[src,np.einsum('bc,fcd->fbd',bary,X[f]).reshape(-1,3)]
 if not len(pp):continue
 d=sd(b,pp,True);r=sd(b,src,False);desired=np.minimum(r,0);desired=np.where(r>.1,.03,desired);gap=desired-d;take=gap>-.25
 if not take.any():continue
 pp=pp[take];gap=gap[take];normal=b.grad(pp);l=N(normal);take=l>.9;pp=pp[take];gap=gap[take];normal=normal[take]/l[take,None];i,w,valid=basis(pp);ii=mp[i];sel=(ii>=0)&(w>0);base=len(rhs)+np.arange(len(pp));rhs.extend(gap.tolist())
 for a in range(3):
  Arows.extend(np.broadcast_to(base[:,None],ii.shape)[sel].tolist());Acols.extend((ii[sel]*3+a).tolist());Avals.extend((w*normal[:,a,None])[sel].tolist())
 row={'bone':name,'rows':len(pp),'violations':int((gap>.02).sum()),'maxDesiredMm':float(gap.max(initial=0))};meta.append(row);print(row,flush=True)
A=coo_matrix((Avals,(Arows,Acols)),shape=(len(rhs),3*n)).tocsr();rhs=np.array(rhs);print('contact matrix',A.shape,'nnz',A.nnz,flush=True)
# Field coefficients bounded to safe modest movement; quadratic hinge.
u=np.zeros(n*3);out=[]
for penalty in [15.,80.]:
 def fun(v):
  kv=K3@v;dv=Div@v;g=np.maximum(rhs-A@v,0);val=.5*(v@kv)+.5*3*(dv@dv)+.5*penalty*(g@g);jac=kv+3*Div.T@dv-penalty*A.T@g;return val,jac
 sol=minimize(fun,u,jac=True,method='L-BFGS-B',bounds=[(-6,6)]*len(u),options={'maxiter':250,'ftol':1e-10,'gtol':1e-6,'maxcor':15});u=sol.x;coeff=np.zeros((ng,3));coeff[free]=u.reshape(-1,3);idx,w,valid=basis(Y);delta=np.einsum('ij,ijk->ik',w,coeff[idx]);assert N(delta[pins]).max()<1e-12;raw=((Y+delta)*S).astype('<f4');assert np.array_equal(raw[pins],raw0[pins]);res=np.maximum(rhs-A@u,0)
 # Global componentwise derivative bound of compact tensor B-spline
 # from differences of adjacent coefficients, in displacement/mm.
 c=coeff.reshape(*shape,3);bounds=np.array([np.max(abs(np.diff(c,axis=i)),axis=(0,1,2))/h for i in range(3)]);fro=float(np.linalg.norm(bounds))
 p=D/f'ambient-contact-{h:g}-{penalty:g}1130.f32';p.write_bytes(raw.tobytes());p0=D/f'ambient-contact-{h:g}-{penalty:g}-field1130.npz';np.savez_compressed(p0,origin=lo,step=h,coeff=c);row={'stepMm':h,'penalty':penalty,'solverIterations':sol.nit,'solverSuccess':bool(sol.success),'maxCorrectionMm':float(N(delta).max()),'linearResidualOver.02':int((res>.02).sum()),'maxLinearResidualMm':float(res.max(initial=0)),'globalDisplacementDerivativeFrobeniusBound':fro,'file':p.name,'sha':H(raw.tobytes()),'fieldSHA':H(p0.read_bytes())};out.append(row);print(row,flush=True)
(D/f'ambient-contact-{h:g}1130.json').write_text(json.dumps({'scope':__doc__,'source':sys.argv[1],'sourceSHA':H(raw0.tobytes()),'rows':out,'constraintMeta':meta,'releaseReady':False},indent=2))
