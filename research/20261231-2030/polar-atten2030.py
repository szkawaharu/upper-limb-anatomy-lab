"""Maximize retained displacement from an independently checked seed
subject to separating-plane cuts for observed new mixed parent pairs.
Each scalar attenuation in [0,1] controls the fixed proposed node
direction. Rejected diagnostic fields are not adopted or reused as
initial fields. Local material/depth violations tighten attenuation
upper bounds and resolve the linear program. Exact independent gates
remain mandatory; no clinical or release claim."""
from pathlib import Path
import os,sys,numpy as np,json,time,hashlib
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
s=Path('research/20261231-1930/deltpost-adaptive1930.py').read_text();s=s[:s.index("tm=load('tm'")].replace("tag=seed+'-adaptive1930'","tag=seed+'-atten2000'")
s=s.replace('fixed=np.union1d(ownerFixed,tempFixed)','fixed=ownerFixed.copy()')
broad=str(float(os.environ.get('ATTEN_BROAD','8')))
s=s.replace(".replace('middle-','deltpost-')",".replace('middle-','deltpost-').replace('w0.max(0)+4<low','w0.max(0)+"+broad+"<low').replace('w0.min(0)-4>high','w0.min(0)-"+broad+">high')")
exec(compile(s,'attenuation-prep','exec'))
exec(compile(Path('research/20261231-2000/source-contact-cuts2000.py').read_text(),'contact-cuts','exec'))
seed=sys.argv[1];proposal=os.environ['ATTEN_PROPOSAL'];extraProposals=os.environ.get('ATTEN_CUT_SOURCE',proposal).split(',');tag=os.environ.get('ATTEN_TAG',proposal+'-atten2000')
z1=np.load(D/(proposal+'.npz'));assert all(np.array_equal(z1[k],z[k])for k in ['lo','n','step','referenceRotation','pinHumerus','pinTrunk'])
Y0=Y.copy();delta=z1['field']-Y0;assert np.array_equal(delta[fixed],np.zeros_like(delta[fixed]));norm=np.linalg.norm(delta,axis=1);active=np.flatnonzero(norm>1e-10);Nvar=len(active);assert Nvar>0;index=np.full(N,-1,int);index[active]=np.arange(Nvar);m.localCols=(active[:,None]*3+np.arange(3)).ravel();trust=float(np.max(np.abs(delta)))+1e-6;assert float(os.environ.get('ATTEN_BROAD','8'))>=np.sqrt(3)*trust
# Actual source-derived objective derivative along the diagnostic direction.
q0,G=metrics(Y0,True);_,VG=screen.metric(Y0,True);_,CG=coverage.metric(Y0,True);g0=VG+.15*CG;gain=-np.sum(g0*delta,axis=1);gain=np.maximum(gain,0);gain=gain/(np.mean(gain[active])+1e-12)+.35*norm/(np.mean(norm[active])+1e-12)+.1
rv=[];cv=[];vv=[];bb=[]
def row(ids,coeff,limit):
 ids=np.asarray(ids,int);coeff=np.asarray(coeff,float);k=index[ids];valid=(k>=0)&(np.abs(coeff)>1e-15);ii=k[valid];x=coeff[valid]
 if not len(ii):return
 # coo duplicates are summed; constraint coefficients remain exact float.
 rv.extend([len(bb)]*len(ii));cv.extend(ii.tolist());vv.extend(x.tolist());bb.append(float(limit))
def capture(cols,vals,slack):
 cols=np.asarray(cols,int).reshape(-1,3);vals=np.asarray(vals,float).reshape(-1,3);j=cols[:,0]//3;assert np.array_equal(cols,3*j[:,None]+np.arange(3))
 row(j,np.sum(vals*delta[j],axis=1),slack)
cuts=witnessedCuts(Y0,trust,capture,extraProposals);print('mixed-cut witnesses',cuts,flush=True)
# Smooth attenuation over moving neighboring lattice nodes; zero
# displacement nodes are not artificial attenuation locks.
edges=np.unique(np.sort(np.c_[ia.ravel(),ib.ravel()],axis=1),axis=0);ea,eb=edges[:,0],edges[:,1];m0=(index[ea]>=0)&(index[eb]>=0);taper=float(os.environ.get('ATTEN_TAPER','.45'))
for i,j in zip(ea[m0],eb[m0]):row([i,j],[1.,-1.],taper);row([j,i],[1.,-1.],taper)
A=coo_matrix((vv,(rv,cv)),shape=(len(bb),Nvar)).tocsr();upper=np.ones(Nvar)
# Dense source guard is sampled around the accepted base and proposed
# trust box; includes actual full-surface adaptive witness samples.
def nop(*_):pass
dr=denseGuard.setup(Y0,trust,nop);print('attenuation active',Nvar,'constraints',len(bb),'dense',[(x['bone'],x['guardPoints'])for x in dr],flush=True)
def material(U):
 A0=g.J(U,ia,ib,h);sv=np.linalg.svd(A0,compute_uv=False);det=np.linalg.det(A0);amin=sv[:,1]*sv[:,2];amax=sv[:,0]*sv[:,1];M=T.T@A0;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0]
 return np.flatnonzero((sv[:,-1]<.5)|(sv[:,0]>2)|(det<.5)|(det>2)|(amin<.5)|(amax>2)|(ev<.012))
def tighten(ids,hard=False):
 ids=np.unique(ids);ids=ids[index[ids]>=0]
 if not len(ids):return False
 mark=np.zeros(N,bool);mark[ids]=True;near=np.unique(np.r_[ea[mark[eb]],eb[mark[ea]]]);near=near[(index[near]>=0)&~np.isin(near,ids)]
 upper[index[ids]]*=0 if hard else .7;upper[index[near]]*=.9;upper[upper<.01]=0.
 return True
start=time.time();best=Y0.copy();bestq=q0;hist=[]
for it in range(1,int(os.environ.get('ATTEN_ITERS','70'))+1):
 opt=linprog(-gain[active],A_ub=A,b_ub=np.array(bb),bounds=list(zip(np.zeros(Nvar),upper)),method='highs')
 if not opt.success:print('LP error',opt.message,flush=True);break
 a=np.zeros(N);a[active]=opt.x;U=Y0+a[:,None]*delta
 bad=material(U);info=dict(iteration=it,materialBad=len(bad),meanAttenuation=float(a[active].mean()),maxDeltaMm=float(np.abs(U-Y0).max()),lpViolation=float(np.max(A@opt.x-np.asarray(bb),initial=0)))
 if len(bad):
  ids=np.unique(np.r_[ia[bad].ravel(),ib[bad].ravel()]);hist.append(info);print('atten',info,flush=True)
  if not tighten(ids,hard=it>25):break
  continue
 failures=[];maximum=0;count=0
 for b,j,w,res in denseGuard.current:
  P=np.einsum('ij,ijk->ik',w,U[j]);d,_,_,flag=b.query(b.back(P));dep=np.maximum(-d,0)-res;maximum=max(maximum,float(dep.max(initial=0)));sel=(dep>.0997)|((flag!=0)&(np.abs(d)>1e-6))
  if sel.any():failures.extend(j[sel].ravel());count+=int(sel.sum())
 aq=adaptive.metric(U);info.update(denseNearMargin=count,adaptive=aq,maxDenseExtraMm=maximum)
 if aq['maxExtraMm']>.094:
  P=np.einsum('ij,ijk->ik',adaptive.w,U[adaptive.j]);d,_,_,_=adaptive.b.query(adaptive.b.back(P));sel=np.maximum(-d,0)-adaptive.reserve>.094;failures.extend(adaptive.j[sel].ravel());count+=int(sel.sum())
 if count:
  hist.append(info);print('atten',info,flush=True)
  if not tighten(np.asarray(failures,int),hard=it>25):break
  continue
 q=metrics(U);q['denseStep']=denseGuard.check(U);info.update(screen=q['screen'],coverage=q['coverage'],adaptive=q['adaptive'],contactProxyLoss=q['contactProxyLoss']);hist.append(info);print('atten candidate',it,info['meanAttenuation'],q['screen']['loss'],q['coverage']['loss'],flush=True)
 if good(q)and not(q['denseStep']['bad']or q['denseStep']['unresolved'])and q['screen']['loss']<q0['screen']['loss'] and q['coverage']['loss']<=q0['coverage']['loss']*1.002 and all(x['loss']<=y['loss']*1.01+1e-7 for x,y in zip(q['screen']['views'],q0['screen']['views'])):best=U.copy();bestq=q
 break
p=(pos(best)[:nraw]*S).astype('<f4');assert np.array_equal(p[C],t.target[C])and not len(material(best));f=D/(tag+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=best,referenceRotation=T,position=p,pinHumerus=ownerFixed,pinTrunk=np.empty(0,int));out=dict(scope=__doc__,seed=seed,proposal=proposal,cutSource=extraProposals,cuts=cuts,activeNodes=Nvar,lpConstraints=len(bb),initial=q0,final=bestq,history=hist,fieldSHA=H(best.tobytes()),positionSHA=H(p.tobytes()),fileSHA=H(f.read_bytes()),seconds=time.time()-start,releaseReady=False);(D/(tag+'.json')).write_text(json.dumps(out,indent=2));print(tag,'DONE',bestq['screen']['loss'],bestq['coverage']['loss'],'same',np.array_equal(best,Y0),flush=True)
denseGuard.close()
for b in B:b.mesh.close()
