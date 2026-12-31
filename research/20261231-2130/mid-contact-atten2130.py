"""Spatial attenuation of a material-feasible H6 shared-chart diagnostic
bone guide. Preserve original true owner supports and fixed nonlocal
posterior support. Use independent actual child-pair separation witnesses
relative to exact common baseline, never treat baseline's existing
positive contacts as allowed production geometry. Exact independent
material/shape/owner/contact/bone and actual display still mandatory."""
from pathlib import Path
import numpy as np,json,gzip,sys,itertools,time,hashlib,importlib.util,vtk,os
from scipy.sparse import coo_matrix,vstack
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid2130');R=Path('/tmp/stock-component1000');G.mkdir(exist_ok=True);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
base='shared-preserve-post2100-h6-snapshot200-clusterrepair2100-polish2100';guide='shared-preserve-boneguide2100-h6-diagnostic80-localpolish2100-nonlinear2100';proposals=sys.argv[1:]or[guide];outtag='mid-contact-atten2130-'+str(len(proposals))
a=np.load(D/(base+'.npz'));b=np.load(D/(guide+'.npz'))
for k in ['lo','n','step','referenceRotation','pinScapula','pinHumerus','posteriorFrozenNodes']:assert np.array_equal(a[k],b[k])
Y=a['field'];d=b['field']-Y;n=a['n'];h=float(a['step']);T=a['referenceRotation'];N=len(Y);owners=np.union1d(a['pinScapula'],a['pinHumerus']);release=b['locallyReleasedPosteriorNodes'];fixed=np.union1d(owners,np.setdiff1d(a['posteriorFrozenNodes'],release));assert np.array_equal(Y[fixed],b['field'][fixed]);active=np.flatnonzero(np.any(d!=0,axis=1));ix=np.full(N,-1,int);ix[active]=np.arange(len(active));assert not np.intersect1d(active,fixed).size
src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')]);exec(src[src.index('def tetra_edges('):src.index('def metrics(')]);ia,ib=tetra_edges(n)
src=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(src[src.index('def met('):src.index('def proj(')])
P=D/(base+'-parts');Q=D/(guide+'-parts')
mid=np.fromfile(P/'v60DeltMid-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(P/'v60DeltMid-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(P/'v60DeltMid-parents.bin','<u4');m0=np.fromfile(P/'v60DeltMid-decoded.bin','<f8').reshape(-1,3)/S;m1=np.fromfile(Q/'v60DeltMid-decoded.bin','<f8').reshape(-1,3)/S
assert np.array_equal(F,np.fromfile(Q/'v60DeltMid-faces.bin','<u4').reshape(-1,3));j,w=weights(mid,a['lo'],n,h);dd=np.einsum('ij,ijk->ik',w,d[j]);assert np.max(np.abs(m0+dd-m1))<2e-9
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);st=next(x for x in sr['source']if x['id']=='v60DeltAnt')
def read(path,q,typ):
 raw=(path/q['name']).read_bytes();assert H(raw)==q['sha'];return np.frombuffer(raw,typ).reshape(-1,3)
V=read(R,pose['files']['v60DeltAnt'],'<f4').astype(float)/S;FA=read(R/'reference',st['files']['faces'],'<u4')
# The exact witness ledger contains one representative actual child per source parent.
# Expand to every broad candidate child pair belonging to the newly hit parent pairs.
old=json.load(gzip.open(P/'v60DeltMid--v60DeltAnt-ledger.json.gz'));oldset={(q['parentA'],q['parentB'])for q in old['witnesses']}
rv=[];cv=[];vs=[];rhs=[];cutRows=[];allchild=set();parents=set()
def addrow(nodes,coeff,lim):
 v=ix[nodes];m=(v>=0)&(np.abs(coeff)>1e-15)
 if not m.any():return
 rv.extend([len(rhs)]*int(m.sum()));cv.extend(v[m].tolist());vs.extend(coeff[m].tolist());rhs.append(float(lim))
def sat(T0,U):
 ea=T0[[1,2,0]]-T0;eb=U[[1,2,0]]-U;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);ax=np.r_[na[None,:],nb[None,:],np.cross(ea[:,None,:],eb[None,:,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)]
 ln=np.linalg.norm(ax,axis=1);ax=ax[ln>1e-12]/ln[ln>1e-12,None];A=T0@ax.T;B=U@ax.T;g1=B.min(0)-A.max(0);g2=A.min(0)-B.max(0);z=int(np.argmax(np.r_[g1,g2]));sgn=1 if z<len(ax)else-1;ind=z%len(ax);gap=float(g1[ind]if sgn==1 else g2[ind]);return gap,ax[ind]*sgn
for tag in proposals:
 Q0=D/(tag+'-parts');r=json.load(gzip.open(Q0/'v60DeltMid--v60DeltAnt-ledger.json.gz'));new={(q['parentA'],q['parentB'])for q in r['witnesses']}-oldset;parents|=new
 pairs=np.fromfile(Q0/'v60DeltMid--v60DeltAnt-pairs.u32','<u4').reshape(-1,2)
 for i,k in pairs:
  i,k=int(i),int(k);p=int(pa[i]);key=(i,k)
  if (p,k) not in new or key in allchild:continue
  allchild.add(key);A0=m0[F[i]];B0=V[FA[k]];gap,ax=sat(A0,B0)
  if gap<=1e-9:
   cutRows.append(dict(child=i,ant=k,parent=p,gap=gap,cut=False));continue
  bound=float((B0@ax).min()-min(.2*gap,max(.05*gap,1e-7)))
  for q in F[i]:
   q=int(q);addrow(j[q],w[q]*(d[j[q]]@ax),bound-float(m0[q]@ax))
  cutRows.append(dict(child=i,ant=k,parent=p,gap=gap,cut=True))
print('witness cuts',len(parents),len(allchild),len(rhs),'nonseparated numeric',sum(not q['cut']for q in cutRows),flush=True)
# Need baseline vertices to keep actual separation in exact gates, not claim
# a numerical SAT margin is an exact certificate. Spatial attenuation smooth.
edges=np.unique(np.sort(np.c_[ia.ravel(),ib.ravel()],axis=1),axis=0);ea,eb=edges[:,0],edges[:,1];mm=(ix[ea]>=0)&(ix[eb]>=0);coord=np.indices(tuple(n)).reshape(3,-1).T;mm&=(np.abs(coord[ea]-coord[eb]).sum(1)==1)
taper=float(os.environ.get('TAPER','.30'))
for i,k in zip(ea[mm],eb[mm]):addrow(np.array([i,k]),np.array([1.,-1.]),taper);addrow(np.array([k,i]),np.array([1.,-1.]),taper)
# Source-point bone severity improvement objective, plus small displacement
# preference. Exact all82 numerical bounds still evaluated independently.
rig=pose['meta']['bones'];atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={r['id']:r for r in atlas['verified']};sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
weight=np.zeros(len(mid));rows=[]
for bone,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl')]:
 path=Path('/tmp/atlas0530')/fn;assert H(path.read_bytes())==idmap[fn[:-4]]['sha256'];rr=vtk.vtkSTLReader();rr.SetFileName(str(path));rr.Update();r0=rr.GetOutput();vv=vtk_to_numpy(r0.GetPoints().GetData()).astype(float);B0=np.c_[-(vv[:,0]+14),1.7/S+vv[:,2]-1341,vv[:,1]+72+.08/S];BF=vtk_to_numpy(r0.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(r0);q=rig[bone];rot=Rotation.from_quat(q['q']);bp=np.asarray(q['p'])/S;br=np.asarray(q['rest'])/S;a0=rot.inv().apply(m0-bp)+br;a1=rot.inv().apply(m1-bp)+br;lo=B0.min(0);hi=B0.max(0);sel=((np.minimum(a0,a1)<=hi)&(np.maximum(a0,a1)>=lo)).all(1);ks=np.flatnonzero(sel);M=nd.Mesh(B0,BF);ds,*_=M.query(mid[ks],threads=4);d0,*_=M.query(a0[ks],threads=4);d1,*_=M.query(a1[ks],threads=4);M.close();reserve=np.maximum(-ds,0);err0=np.maximum(np.maximum(-d0,0)-reserve-.1,0);err1=np.maximum(np.maximum(-d1,0)-reserve-.1,0);g=np.maximum(err0**2-err1**2,0);weight[ks]+=g;rows.append(dict(bone=bone,baseSeverity=float(err0@err0),guideSeverity=float(err1@err1),improvementWeight=float(g.sum())))
gain=np.bincount(j.ravel(),weights=(weight[:,None]*w).ravel(),minlength=N);norm=np.linalg.norm(d,axis=1);gain=gain[active]/max(1e-12,gain[active].mean())+.12*norm[active]/max(1e-12,norm[active].mean())+.015
AA=coo_matrix((vs,(rv,cv)),shape=(len(rhs),len(active))).tocsr();rh=np.asarray(rhs);assert rh.min(initial=0)>-1e-8
upper=np.ones(len(active));hist=[];best=Y.copy();bestA=0.;nmax=int(os.environ.get('ATTEN_ITERS','65'))
def material(U):
 A0=J(U,ia,ib,h);sv=np.linalg.svd(A0,compute_uv=False);det=np.linalg.det(A0);ar0=sv[:,1]*sv[:,2];ar1=sv[:,0]*sv[:,1];M=T.T@A0;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0]
 bad=np.flatnonzero((sv[:,2]<.5)|(sv[:,0]>2)|(det<.5)|(det>2)|(ar0<.5)|(ar1>2)|(ev<.005));return bad
for it in range(1,nmax+1):
 opt=linprog(-gain, A_ub=AA,b_ub=rh,bounds=list(zip(np.zeros(len(active)),upper)),method='highs',options={'time_limit':45})
 if not opt.success:print('LP failed',it,opt.message,flush=True);break
 alpha=np.zeros(N);alpha[active]=opt.x;U=Y+alpha[:,None]*d;assert np.array_equal(U[fixed],Y[fixed]);bad=material(U);score=float(gain@opt.x/gain.sum());hist.append(dict(iteration=it,badTets=len(bad),gainFraction=score,meanAlpha=float(opt.x.mean()),maxDeltaMm=float(np.linalg.norm(U-Y,axis=1).max())))
 print(hist[-1],flush=True)
 if not len(bad):best=U.copy();bestA=score;break
 # Shrink only support in violating cells; spreading to immediate
 # active neighbors avoids sharp attenuation gradients.
 ids0=np.unique(np.r_[ia[bad].ravel(),ib[bad].ravel()]);ids0=ids0[ix[ids0]>=0]
 if not len(ids0):break
 mark=np.zeros(N,bool);mark[ids0]=True;near=np.unique(np.r_[ea[mark[eb]],eb[mark[ea]]]);near=near[(ix[near]>=0)&~np.isin(near,ids0)];upper[ix[ids0]]*=0.65 if it<32 else .35;upper[ix[near]]*=.9;upper[upper<.004]=0
 if time.time()-ts>450:break
p0=D/(outtag+'.npz');meta={k:b[k]for k in b.files};meta['field']=best;np.savez_compressed(p0,**meta)
q=dict(scope=__doc__,base=base,guide=guide,cutSources=proposals,newParentWitnesses=len(parents),childWitnesses=len(allchild),cuts=cutRows,boneObjective=rows,activeNodes=len(active),constraints=len(rhs),history=hist,bestGainFraction=bestA,fieldSHA=H(best.tobytes()),fileSHA=H(p0.read_bytes()),releaseReady=False);(G/(outtag+'.json')).write_text(json.dumps(q,indent=2));print(outtag,'DONE',bestA,'seconds',time.time()-ts,flush=True)
