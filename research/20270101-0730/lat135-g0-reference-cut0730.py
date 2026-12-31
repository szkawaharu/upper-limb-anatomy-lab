"""Numerical stronger-reference screening for same group0 artificial
checkpoint and true measured135° original pin pairs. No shape change,
no new owner, no relaxation of material bounds; optimization reference
only. The linear support cuts are necessary for the two stated
strong-monotonicity screens, not a feasibility or release proof."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,time
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
H=lambda b:hashlib.sha256(b).hexdigest();p=Path(sys.argv[1]);q=json.load(open(p.with_suffix('.json')));z=np.load(p);Y=z['field'];t=float(q['fraction']);assert H(p.read_bytes())==q['fileSHA'] and q['metrics']['badTets']==q['metrics']['monotoneBadTets']==0 and q['group']==0
spec=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
pin=g.ids[g.grp[g.ids]==0];owner=g.owners[g.grp[g.ids]==0];assert not (owner==1).any();a=g.X[pin];b=a.copy();b[owner==2]=g.transform(a[owner==2],2,g.rigs[135]);ii,jj=np.triu_indices(len(a),1);u=a[ii]-a[jj];v=b[ii]-b[jj];nn=np.einsum('ij,ij->i',u,u);keep=nn>1e-16;u=u[keep];v=v[keep];nn=nn[keep]
C=(v[:,:,None]*u[:,None,:]/nn[:,None,None]).reshape(-1,9)
ia,ib=g.tetra_edges(z['n']);J=g.J(Y,ia,ib,float(q['h']))
r=Rotation.from_quat(g.rigs[135]['humerus']['q']).as_rotvec();R0=Rotation.from_rotvec(r*q['refFrac']).as_matrix();current=Rotation.from_rotvec(r*q['refFrac']*t).as_matrix()
def ev(R):
 A=R.T@J;A=(A+A.transpose(0,2,1))*.5;return np.linalg.eigh(A)
def pm(R):return C@R.ravel()
e,w=ev(current);print('old',float(e[:,0].min()),float(pm(R0).min()),flush=True)
# With endpoint R, linear interpolation R(t)=(1-t)I+tR.
# For unit test vector x, x^T R(t)^T J x = <R,(Jx)x^T>*t +(1-t)x^T J x.
def curcut(I,W):
 x=W[:, :,0];j=np.einsum('nij,nj->ni',J[I],x);c=(j[:,:,None]*x[:,None,:]).reshape(-1,9)*t;bias=(1-t)*np.einsum('ij,ij->i',j,x);return c,bias
Cs=[];bs=[];hist=[];pc=set();R=R0.copy()
for k in range(35):
 ep,W=ev((1-t)*np.eye(3)+t*R);pe=pm(R);ip=np.argsort(pe)[:160];ic=np.argsort(ep[:,0])[:200]
 ip=np.array([j for j in ip if int(j)not in pc],int);pc.update(map(int,ip))
 if len(ip):Cs.append(C[ip]);bs.append(np.zeros(len(ip)))
 cc,dd=curcut(ic,W[ic]);Cs.append(cc);bs.append(dd)
 A=np.concatenate(Cs);B=np.concatenate(bs);opt=linprog(np.r_[np.zeros(9),-1.],A_ub=np.c_[-A,np.ones(len(A))],b_ub=B,bounds=[(-1.5,1.5)]*9+[(None,None)],method='highs');assert opt.success
 R=opt.x[:9].reshape(3,3);ep,_=ev((1-t)*np.eye(3)+t*R);pmin=float(pm(R).min());emin=float(ep[:,0].min());margin=float(opt.x[-1]);actual=min(pmin,emin)
 hist.append(dict(iteration=k,linearConstraints=len(A),lpUpper=margin,allPairMinimum=pmin,allTetraMinimum=emin,determinant=float(np.linalg.det(R))));print(hist[-1],flush=True)
 if margin-actual<2e-5:break
dets=[float(np.linalg.det((1-s)*np.eye(3)+s*R))for s in np.linspace(0,1,33)];out=dict(scope=__doc__,fraction=t,oldReferenceEndpoint=R0.tolist(),originalCheckpointFileSHA=q['fileSHA'],originalCheckpointFieldSHA=q['fieldSHA'],originalReferenceTetraMin=float(e[:,0].min()),originalReferenceFinalPinMin=float(pm(R0).min()),newReferenceEndpoint=R.tolist(),newTetraMin=emin,newFinalPinMin=pmin,linearSampledMinDet=min(dets),pairCount=len(C),ambientTets=len(J),history=hist,releaseReady=False)
Path('research/20270101-0730/lat135-g0-reference-cut0730.json').write_text(json.dumps(out,indent=2))
