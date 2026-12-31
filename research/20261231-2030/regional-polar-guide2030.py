"""Spatial source-aware polar Jacobian guide with conservative nodal
fraction envelope. Different from global rigid blend: each material
tetra receives a local rotation/stretch interpolation fraction derived
from sampled source bone-path reserves. Target only; no accepted material
map or continuous contact claim until global exact independent checks.
"""
from pathlib import Path
import numpy as np,sys,json,hashlib,itertools,heapq
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid2030');P=Path('../grid1500/deltoid-raw');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
seed=sys.argv[1];z=np.load(D/(seed+'.npz'));targetTag='deltpost-a135-h12-mix0.85-1900';q=np.load(D/(targetTag+'.npz'));assert all(np.array_equal(z[k],q[k])for k in ['lo','n','step','pinHumerus']);Y0=z['field'];Y1=q['field'];n=z['n'];h=float(z['step']);T=z['referenceRotation'];N=len(Y0);fixed=z['pinHumerus'];free=np.setdiff1d(np.arange(N),fixed);assert np.array_equal(Y0[fixed],Y1[fixed])
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('g.metrics=met')]);ia,ib=tetra_edges(n);J0=J(Y0,ia,ib,h);J1=J(Y1,ia,ib,h);assert met(J0)['badTets']==met(J1)['badTets']==0
path=G/(seed+'-bone-guide2030-material85-smooth0.02.npz');p=np.load(path);j,w=weights(p['source'],z['lo'],n,h);W=coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),N)).tocsr()
alpha=np.ones(N);mask=w>1e-10;np.minimum.at(alpha,j[mask],np.broadcast_to(p['alpha'][:,None],w.shape)[mask]);node=np.indices(tuple(n)).reshape(3,-1).T*h+z['lo']
E=np.unique(np.sort(np.c_[ia.ravel(),ib.ravel()],axis=1),axis=0);adj=[[]for _ in alpha]
for i,l in E:
 d=np.linalg.norm(node[i]-node[l]);adj[i].append((int(l),float(d)));adj[l].append((int(i),float(d)))
rawAlpha=alpha.copy();heap=[(float(x),i)for i,x in enumerate(alpha)];heapq.heapify(heap);k=.025
while heap:
 x,i=heapq.heappop(heap)
 if x>alpha[i]+1e-14:continue
 for j0,d in adj[i]:
  v=x+k*d
  if v<alpha[j0]-1e-14:alpha[j0]=v;heapq.heappush(heap,(v,j0))
assert np.all(alpha<=rawAlpha+1e-12);print('alpha node quantiles',np.quantile(alpha,[0,.1,.25,.5,.75,.9,1]),'source fraction mean',float(np.mean(W@alpha)),flush=True)
def factors(A):
 u,v,w=np.linalg.svd(A,full_matrices=False);rot=u@w;assert np.linalg.det(rot).min()>0;logU=w.transpose(0,2,1)@((np.log(v)[:,:,None])*w);return rot,logU
R0,L0=factors(J0);R1,L1=factors(J1);omega=Rotation.from_matrix(R1@R0.transpose(0,2,1)).as_rotvec()
# Each Freudenthal tetra uses four path vertices; ia first, ib endpoints.
tets=np.c_[ia[:,0],ib];ta=alpha[tets].mean(1)
def guide(scale):
 t=scale*ta;U0=(1-t[:,None,None])*L0+t[:,None,None]*L1;e,V=np.linalg.eigh(U0);U=(V*np.exp(e)[:,None,:])@V.transpose(0,2,1);rot=Rotation.from_rotvec(omega*t[:,None]).as_matrix()@R0;return rot@U
def assess(A):
 r=met(A);m=T.T@A;ev=np.linalg.eigvalsh((m+m.transpose(0,2,1))*.5)[:,0];r.update(monoMin=float(ev.min()),monoBad=int((ev<.012).sum()));return r
F=np.fromfile(P/'v60DeltPost-faces.bin','<u4').reshape(-1,3);X=p['source'][:22013];a=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2;mass=np.bincount(F.ravel(),weights=np.repeat(a/3,3),minlength=len(X));mass*=1000/mass.sum();mass=np.r_[mass,np.full(len(p['source'])-len(X),200./(len(p['source'])-len(X)))]
K=graph(ia,ib,N);aa=ia.ravel();bb=ib.ravel();B=W.T@diags(mass)@W;mu=1e-6;beta=.05;LL=K+beta*B+diags(np.full(N,mu));fac=splu(LL[free][:,free].tocsc());fixedTerm=LL[free][:,fixed]@Y0[fixed];P0=W@Y0;P1=W@Y1
rows=[]
for t in [.3,.5,.75,1.]:
 Jt=guide(t);L=Y0+t*alpha[:,None]*(Y1-Y0);q0=assess(Jt);q1=assess(J(L,ia,ib,h));target=W@L;tar=Jt.transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=tar[:,i],minlength=N)-np.bincount(aa,weights=tar[:,i],minlength=N)for i in range(3)],1)+beta*W.T@(mass[:,None]*target)+mu*L
 Y=Y0.copy();Y[free]=fac.solve(rhs[free]-fixedTerm);Y[fixed]=Y0[fixed];q2=assess(J(Y,ia,ib,h));d0=float(np.sqrt(np.mean(np.sum((W@Y-P1)**2,axis=1))));d1=float(np.sqrt(np.mean(np.sum((W@L-P1)**2,axis=1))));tag=seed+f'-regional-polar2030-t{t:g}';out=G/(tag+'.npz');np.savez_compressed(out,lo=z['lo'],n=n,step=h,field=Y,referenceRotation=T,pinHumerus=fixed,pinTrunk=np.empty(0,int),idealJacobian=Jt,nodeAlpha=alpha)
 row=dict(t=t,nodeAlphaQuantiles=np.quantile(alpha,[0,.1,.25,.5,.75,.9,1]).tolist(),idealMaterial=q0,directMaterial=q1,integratedMaterial=q2,integratedTargetRMSMm=d0,directTargetRMSMm=d1,maxNodeShiftMm=float(np.abs(Y-Y0).max()),fieldSHA=H(Y.tobytes()),idealJacobianSHA=H(Jt.tobytes()),fileSHA=H(out.read_bytes()),releaseReady=False);rows.append(row);print(t,'ideal',q0['badTets'],'linear',q1['badTets'],'integrated',q2['badTets'],'shift',round(row['maxNodeShiftMm'],3),'RMS',round(d0,3),flush=True)
(G/(seed+'-regional-polar2030.json')).write_text(json.dumps(dict(scope=__doc__,seed=seed,rows=rows,releaseReady=False),indent=2))
