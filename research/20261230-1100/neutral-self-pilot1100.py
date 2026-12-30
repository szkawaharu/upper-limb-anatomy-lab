"""Local research separating-plane correction of identified nonadjacent
self collisions in neutral native lat part 0. No topology, owner, seam or
other muscle changes. Exact triangle proof required afterward."""
from pathlib import Path
import numpy as np,json,hashlib,sys,vtk
from scipy.optimize import minimize
from scipy.sparse import kron,eye
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
exec(Path('../../work1100/results/neutral-continuation1100.py').read_text().split('mode=sys.argv[1]')[0])
name=sys.argv[1];raw0=np.fromfile(OUT/name,'<f4').reshape(-1,3);z=raw0[I].astype(float)/S;rr=json.load(open(OUT/(Path(name).stem+'-self-sheet1100.json')));assert rr['candidateSHA']==H(raw0.tobytes());pa=next(r for r in rr['rows']if r.get('part')=='0');pairs0=np.array(pa['nonadjacent']['addedPairs'],int);ff=mp[F[(labels[F]==0).all(1)]];assert (ff>=0).all()
def axis(a,b):
 ea=a[[1,2,0]]-a;eb=b[[1,2,0]]-b;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);ax=np.r_[na[None],nb[None],np.cross(ea[:,None],eb[None,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)];ln=N(ax);ax=ax[ln>1e-12]/ln[ln>1e-12,None];pa=a@ax.T;pb=b@ax.T;g1=pa.min(0)-pb.max(0);g2=pb.min(0)-pa.max(0);k=int(np.argmax(np.r_[g1,g2]));return (ax[k],float(g1[k]))if k<len(ax)else(-ax[k-len(ax)],float(g2[k-len(ax)]))
def proper(a,b):
 a=a-a.mean(0);b=b-b.mean(0);u,s,v=np.linalg.svd(a.T@b);q=v.T@u.T
 if np.linalg.det(q)<0:v[-1]*=-1;q=v.T@u.T
 return q
active0=np.zeros(n,bool);active0[ff[pairs0].ravel()]=True;E=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
for _ in range(4):active0[E[active0[E].any(1)].ravel()]=True
active0[pairs[active0[pairs].any(1)].ravel()]=True;active0[mp[pins]]=False;free=np.flatnonzero(active0);local=np.full(n,-1,int);local[free]=np.arange(len(free));faceSel=active0[f].any(1);fd=np.repeat(faceSel,2);DL=Dg[fd][:,free];wf=w0[fd];K0=DL.T@diags(wf)@DL+diags(mass[free]*.03+.01);K3=kron(K0,eye(3),format='csr');J0=(Dg[fd]@z).reshape(-1,2,3).transpose(0,2,1)
rr=[];cc=[];vv=[];bb=[];plain=[]
def add(a,b,n,rhs):
 k=len(bb);bb.append(rhs)
 for i,sg in [(a,1),(b,-1)]:
  if i>=0 and local[i]>=0:
   for d in range(3):rr.append(k);cc.append(3*local[i]+d);vv.append(sg*n[d])
for i,j in pairs0:
 a=ff[i];b=ff[j];v1=x[a];v2=x[b];n,gap=axis(v1,v2)
 if gap<=1e-8:plain.append({'pair':[int(i),int(j)],'sourceGap':gap,'unresolved':True});continue
 R0=proper(np.r_[v1,v2],np.r_[z[a],z[b]]);n=R0@n;g=float(np.min(z[a]@n)-np.max(z[b]@n));want=min(gap*.25,.002)
 for u in a:
  for w in b:add(u,w,n,want-float((z[u]-z[w])@n))
 plain.append({'pair':[int(i),int(j)],'sourceGap':gap,'candidateProjectionGap':g,'requiredGap':want})
print('local',len(free),'pair constraints',len(bb),'unresolvedAxis',sum(q.get('unresolved',False)for q in plain),flush=True)
# Relative source sheet proximity constraints, linearized at candidate.
pp=pairs[active0[pairs].any(1)];norm=z[pp[:,0]]-z[pp[:,1]];l=N(norm);unit=norm/np.maximum(l[:,None],1e-20);dist0=N(x[pp[:,0]]-x[pp[:,1]]);numSelf=len(bb)
for (i,j),q,d,g in zip(pp,unit,dist0,l):
 add(i,j,q,.515*d-g);add(i,j,-q,g-1.985*d)
numPair=len(bb)
# Guard current signed bone depth locally. Only humerus and scapula
# relevant at this pilot; independent full all-bone audit after solving.
AT=Path('/tmp/atlas0530');s=S;bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
def sd(b,v,pose=True):
 q=b.back(v)if pose else v;u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(q));b.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(q),deep=False),u);return vtk_to_numpy(u).copy()
for k,fn in [('humerus','FMA23130.stl'),('scapula','FMA13395.stl')]:
 bone=Bone(fn,rig['0'][k]);q=bone.back(z[free]);ii=free[((q>=bone.lo-3)&(q<=bone.hi+3)).all(1)];d=sd(bone,z[ii]);r0=sd(bone,x[ii],False)
 desired=np.minimum(r0,0);ok=(d<desired+.5);ii=ii[ok];d=d[ok];desired=desired[ok];g=bone.grad(z[ii]);l=N(g);good=l>.9
 for i,n,a0,b0 in zip(ii[good],g[good]/l[good,None],d[good],desired[good]):add(i,-1,n,b0-a0)
A=coo_matrix((vv,(rr,cc)),shape=(len(bb),len(free)*3)).tocsr();bb=np.array(bb);pw0=np.r_[np.full(numSelf,80.),np.full(numPair-numSelf,25.),np.full(len(bb)-numPair,100.)]
# Metric strain objective and signed closed shell volume preservation
# (linearized, independent checks elsewhere).
G=[]
for k in [0,7,8,9]:
 g0=f[labels[f0[:,0]]==k];t=z[g0]-z[np.unique(g0)].mean(0);g=np.zeros_like(z)
 for j in range(3):np.add.at(g,g0[:,j],np.cross(t[:,(j+1)%3],t[:,(j+2)%3])/6)
 h=g[free].ravel();G.append(h/max(N(h),1e-20))
G=np.array(G)
def fun(u):
 k=K3@u;gap=np.maximum(bb-A@u,0);v=G@u;J=J0+(DL@u.reshape(-1,3)).reshape(-1,2,3).transpose(0,2,1);er=J-project(J)
 val=.5*u@k+.5*(pw0*gap)@gap+10*(v@v)+10*np.einsum('i,ijk,ijk->',wf[::2],er,er);jac=k-A.T@(pw0*gap)+20*G.T@v+20*(DL.T@(wf[:,None]*er.transpose(0,2,1).reshape(-1,3))).ravel();return val,jac
sol=minimize(fun,np.zeros(len(free)*3),jac=True,method='L-BFGS-B',bounds=[(-.6,.6)]*(len(free)*3),options={'maxiter':250,'ftol':1e-12,'gtol':1e-7,'maxcor':10});v=z.copy();v[free]+=sol.x.reshape(-1,3);raw=raw0.copy();raw[active]=(v[mp[active]]*S).astype('<f4');assert np.array_equal(raw[pins],raw0[pins]) and np.array_equal(raw[seamA],raw[seamB]);p=OUT/'low-self-pilot-fixed1100.f32';p.write_bytes(raw.tobytes());gap=np.maximum(bb-A@sol.x,0);row={'scope':__doc__,'source':name,'inputSHA':H(raw0.tobytes()),'candidateSHA':H(raw.tobytes()),'sourcePairs':len(pairs0),'activeNodes':len(free),'linearSelfResidual':int((gap[:numSelf]>.00001).sum()),'maxSelfResidualMm':float(gap[:numSelf].max(initial=0)),'maxMoveMm':float(N(v-z).max()),'shape':measures(raw[I].astype(float)/S),'axisRows':plain,'releaseReady':False};(OUT/'neutral-self-pilot1100.json').write_text(json.dumps(row,indent=2));print({k:v for k,v in row.items()if k!='axisRows'},flush=True)
