"""Bone-aware local material-trust refinement of a material-feasible
diagnostic common field. Preserve original raw/virtual scapula + humerus
owner node groups. Compare strictly frozen posterior versus explicitly
small local release only around unavoidable frozen middle bone witnesses.
No true owner reassignment. No adoption before exact independent gates."""
from pathlib import Path
import sys,os,json,hashlib,time,itertools,importlib.util,numpy as np,vtk
from scipy.sparse import coo_matrix,hstack,eye,vstack,csr_matrix
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid2100');R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
tag=sys.argv[1];mode=sys.argv[2];assert mode in ['strict','local'];z=np.load(D/(tag+'.npz'));Y=z['field'].copy();n=z['n'];h=float(z['step']);T=z['referenceRotation'];owners=np.union1d(z['pinScapula'],z['pinHumerus']);post=z['posteriorFrozenNodes'];N=len(Y);vi=np.indices(tuple(n)).reshape(3,-1).T;node=vi*h+z['lo']
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
ia,ib=tetra_edges(n);ts=time.time();history=[];P=D/(tag+'-parts');mid=np.fromfile(P/'v60DeltMid-source-mm.bin','<f8').reshape(-1,3);ps=np.fromfile(P/'v60DeltPost-source-mm.bin','<f8').reshape(-1,3);X=np.r_[mid,ps];nm=len(mid);js,ws=weights(X,z['lo'],n,h);isMid=np.arange(len(X))<nm
wit=json.load(open(G/'mid-frozen-bone-witness2100.json'))['witness'];idx=np.unique([a['localIndex']for a in wit]);release=np.array([],int)
if mode=='local':
 scope=np.unique(js[idx][ws[idx]>1e-12]);m=np.zeros(N,bool);m[scope]=True;ring=np.flatnonzero(m[ia].any(1)|m[ib].any(1));release=np.setdiff1d(np.intersect1d(post,np.unique(np.r_[ia[ring].ravel(),ib[ring].ravel()])),owners)
fixed=np.union1d(owners,np.setdiff1d(post,release));fixedRef=Y[fixed].copy();print('mode',mode,'source rows',len(X),'post frozen',len(post),'locally released post nodes',len(release),'true owners fixed',len(owners),flush=True)
rig=next(a['meta']['bones']for a in json.load(open(R/'receipt.json'))['poses']if a['angle']==135);atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={r['id']:r for r in atlas['verified']};spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
B=[]
for bone,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idmap[fn[:-4]]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();a=rd.GetOutput();v=vtk_to_numpy(a.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a)
 q=rig[bone];rot=Rotation.from_quat(q['q']);bp=np.asarray(q['p'])/S;br=np.asarray(q['rest'])/S;M=nd.Mesh(V,F);reserve=np.zeros(len(X));sel=((X>=V.min(0))&(X<=V.max(0))).all(1);d,_,_,flags,_=M.query(X[sel],threads=4);assert not np.any((flags!=0)&(np.abs(d)>1e-6));reserve[sel]=np.maximum(-d,0)
 B.append((bone,V,F,rot,bp,br,M,reserve))
def pos(Y):return np.einsum('ij,ijk->ik',ws,Y[js])
def boneEval(Y,ret=False):
 P0=pos(Y);rows=[];bad=[]
 for bone,V,F,rot,bp,br,M,reserve in B:
  Q0=rot.inv().apply(P0-bp)+br;ix=np.flatnonzero(((Q0>=V.min(0))&(Q0<=V.max(0))).all(1));d,_,_,fl,_=M.query(Q0[ix],threads=4);dep=np.maximum(-d,0)-reserve[ix];bad0=dep>.1;err=np.maximum(dep-.1,0);midmask=isMid[ix];rows.append(dict(bone=bone,midBad=int((bad0&midmask).sum()),postBad=int((bad0&~midmask).sum()),midSeverity=float(np.sum(err[midmask]**2)),maxMid=float(dep[midmask].max(initial=0)),maxPost=float(dep[~midmask].max(initial=0)),flags=int(((fl!=0)&(np.abs(d)>1e-6)).sum())))
  valid=bad0&midmask
  if ret:bad.extend([(float(e),int(i),bone)for i,e in zip(ix[valid],err[valid])])
 return rows,bad
src=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(src[src.index('def scalar('):src.index('base,_,_=evaluate(Y)')])
def key(rows):return (sum(a['postBad']+a['flags']for a in rows),sum(a['midSeverity']for a in rows),sum(a['midBad']for a in rows))
focus=set(map(int,idx));start,bad=boneEval(Y,True);mat,*_=evaluate(Y);assert mat[0]==0;assert key(start)[0]==0;best=Y.copy();bestKey=key(start);print('initial',start,bestKey,flush=True);trust=.20
for it in range(1,18):
 old,bad=boneEval(Y,True);bkey=key(old);bad.sort(reverse=True);bad=[q for q in bad if q[1] in focus and np.any(~np.isin(js[q[1]][ws[q[1]]>1e-12],fixed))]
 if not len(bad):break
 _,pick,bname=bad[min((it-1)%12,len(bad)-1)];center=(X[pick]-z['lo'])/h
 active=np.setdiff1d(np.flatnonzero(np.max(np.abs(vi-center),axis=1)<=2.8),fixed)
 if not len(active):continue
 mask=np.zeros(N,bool);mask[active]=True;affected=np.flatnonzero(mask[ia].any(1)|mask[ib].any(1));A=J(Y,ia[affected],ib[affected],h);vals,GJ=scalar(A,True)
 loc=np.full(N,-1,int);loc[active]=np.arange(len(active));a=loc[ia[affected]];b=loc[ib[affected]]
 g=GJ.transpose(0,1,3,2).reshape(-1,9)/h;ca=np.repeat((a[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((b[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9)
 la=np.broadcast_to((a>=0)[:,None,:,None],(len(a),7,3,3)).reshape(-1,9);lb=np.broadcast_to((b>=0)[:,None,:,None],(len(b),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(affected)*7),9)
 A0=coo_matrix((np.r_[g[la],-g[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(affected)*7,len(active)*3)).tocsr();rhs=(vals-lim).ravel();assert rhs.min()>-1e-8;materialRhs=rhs.copy();materialMarginRhs=rhs-np.tile(margin,len(affected))
 # Linearized depth constraints on affected source points. New posterior or
 # already-valid points are hard (unchanged tolerance); currently adverse
 # middle samples acquire penalized slack.
 points=np.flatnonzero((mask[js]&(ws>1e-12)).any(1));P0=pos(Y);RHS=[];RV=[];CV=[];VV=[];cost=[];row=0;MATS=[A0];bb=[rhs]
 for bone,V,F,rot,bp,br,M,reserve in B:
  Q0=rot.inv().apply(P0[points]-bp)+br;near=((Q0>=V.min(0)-trust*2)&(Q0<=V.max(0)+trust*2)).all(1);ii=points[near];Q0=Q0[near];d,f,bc,fl,_=M.query(Q0,threads=3)
  dep=np.maximum(-d,0)-reserve[ii];dir0=Q0-np.einsum('ij,ijk->ik',bc,V[F[f]]);norm=np.linalg.norm(dir0,axis=1);valid=norm>1e-12;dr=rot.apply(dir0/np.maximum(norm[:,None],1e-15)*np.sign(d)[:,None]);# signed-distance gradient
  for j in np.flatnonzero(valid):
   i=ii[j];target=-reserve[i]-.085
   if dep[j]<=.1 or i>=nm:target=min(d[j],target)
   lim0=d[j]-target
   if lim0>trust*2:continue
   for n0,w0 in zip(js[i],ws[i]):
    if loc[n0]<0 or not w0:continue
    RV.extend([row]*3);CV.extend((3*loc[n0]+np.arange(3)).tolist());VV.extend((-w0*dr[j]).tolist())
   RHS.append(float(lim0));cost.append(1.0 if i<nm and dep[j]>.1 else 0.0);row+=1
 if row==0:continue
 AB=coo_matrix((VV,(RV,CV)),shape=(row,len(active)*3)).tocsr()
 allA=vstack([A0,A0,AB],format='csr');rhs=np.r_[materialRhs,materialMarginRhs,RHS];c0=np.r_[np.zeros(A0.shape[0]),np.full(A0.shape[0],100.),cost];amp=np.asarray(abs(allA).sum(1)).ravel()*trust;keep=rhs<amp+1e-10;allA=allA[keep];rhs=rhs[keep];c0=c0[keep]
 slack=np.flatnonzero(c0>0);nv=len(active)*3;ns=len(slack);S0=coo_matrix((-np.ones(ns),(slack,np.arange(ns))),shape=(len(rhs),ns)).tocsr();I=eye(nv,format='csr');Q=csr_matrix((nv,ns));L=vstack([hstack([allA,S0,csr_matrix((len(rhs),nv))]),hstack([I,Q,-I]),hstack([-I,Q,-I])],format='csr');limrhs=np.r_[rhs,np.zeros(nv*2)];c=np.r_[np.zeros(nv),c0[slack],np.full(nv,.006)]
 opt=linprog(c,A_ub=L,b_ub=limrhs,bounds=[(-trust,trust)]*nv+[(0,None)]*ns+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':18})
 if not opt.success:print('no LP',it,opt.message,flush=True);trust=max(.04,trust*.8);continue
 delta=opt.x[:nv].reshape(-1,3);acc=None
 for al in [1.,.5,.25,.125,.0625,.03125]:
  U=Y.copy();U[active]+=al*delta;mk,*_=evaluate(U)
  if mk[0]:
   print('finite material failed',it,al,mk,flush=True);continue
  rr,_=boneEval(U);bk=key(rr)
  if bk[0]==0 and bk[1]<bkey[1]-1e-6 and (acc is None or bk<acc[0]):acc=(bk,U,rr,al)
 if acc is None:print('no finite safe',it,bkey,flush=True);trust=max(.04,trust*.8)
 else:
  bk,Y,rr,al=acc;best=Y.copy();bestKey=bk;trust=min(.45,trust*1.1);history.append(dict(iteration=it,trust=trust,active=len(active),affectedTets=len(affected),boneRows=rr,alpha=al));print('bone repair',it,bk,'alpha',al,'seconds',round(time.time()-ts),flush=True)
  name=tag+'-bonecluster-focused-'+mode+'2100';dct={k:z[k]for k in z.files};dct['field']=best;dct['locallyReleasedPosteriorNodes']=release;f=D/(name+'.npz');np.savez_compressed(f,**dct);(G/(name+'.json')).write_text(json.dumps(dict(scope=__doc__,seed=tag,mode=mode,initial=start,best=rr,releaseNodes=release.tolist(),history=history,fieldSHA=H(best.tobytes()),fileSHA=H(f.read_bytes()),releaseReady=False),indent=2))
 if time.time()-ts>240:break
for *_,M,res in B:M.close()
assert np.array_equal(best[fixed],fixedRef);print('DONE',mode,bestKey,flush=True)
