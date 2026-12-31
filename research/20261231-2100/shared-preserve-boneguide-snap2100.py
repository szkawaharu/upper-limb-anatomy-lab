"""Joint middle/posterior source chart, dynamic source-relative bone
projection soft guide. Independently rebuild from source rigid blend.
No rejected contact field is used as adopted initial geometry. Reproject
each current raw/virtual and subdivided sampled point against measured
closed shoulder bones, then fit common chart with true pins and material
constraints. Samples are not a full surface or release certificate."""
from pathlib import Path
import sys,os,numpy as np,json,hashlib,time,importlib.util,re,vtk
from vtk.util.numpy_support import vtk_to_numpy
s=Path('research/20261231-2030/shared-midpost-chart2030.py').read_text()
exec(compile(s[:s.index('for wt in [0.,.01')].replace('(ev<.012)','(ev<.0051)'),'build-common-source','exec'))
G=Path('../grid2100')
startTag='shared-preserve-post2100-h6-snapshot200-clusterrepair2100-polish2100'
zz=np.load(D/(startTag+'.npz'));assert np.array_equal(zz['lo'],lo)and np.array_equal(zz['n'],n)
T=zz['referenceRotation'];P0=D/(startTag+'-parts')
midCanon=np.fromfile(P0/'v60DeltMid-source-mm.bin','<f8').reshape(-1,3)
wit=json.load(open(G/'mid-frozen-bone-witness2100.json'))['witness'];idx=np.unique([a['localIndex']for a in wit]);u=midCanon[idx];j0,w0=weights(u,lo,n,h);scope=np.unique(j0[w0>1e-12]);m0=np.zeros(N,bool);m0[scope]=True;rr0=np.flatnonzero(m0[ia].any(1)|m0[ib].any(1))
release=np.setdiff1d(np.intersect1d(zz['posteriorFrozenNodes'],np.unique(np.r_[ia[rr0].ravel(),ib[rr0].ravel()])),fixed)
postFrozen=np.setdiff1d(zz['posteriorFrozenNodes'],release);fixed=np.union1d(fixed,postFrozen);free=np.setdiff1d(np.arange(N),fixed);ownerRef[fixed]=zz['field'][fixed];ref=zz['field'].copy();print('material feasible diagnostic start; true owners and posterior except local42 preserved',len(release),flush=True)
s0=Path('research/20261231-1000/component-grid-area1000.py').read_text();s0=s0[s0.index('def proj('):s0.index('g.metrics=met')].replace('.515','.501').replace('1.985','1.998');exec(s0)
fm=np.zeros(N,bool);fm[fixed]=True;full=fm[ia].all(1)&fm[ib].all(1)
def projM(A0):
 C=proj(A0);M=T.T@C;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];k=np.clip((.008-ev)/np.maximum(1-ev,1e-12),0,1);C=C*(1-k[:,None,None])+T*k[:,None,None];C[full]=J(ownerRef,ia[full],ib[full],h);return C

sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={r['id']:r for r in atlas['verified']}
# Add original canonical subdivided corners (exact source topology) to guide;
# every original raw and virtual pin is still represented by original W.
sample=[];masses=[]
for p in parts:
 X,F=p['raw'],p['faces'];edges=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 Q=np.r_[X, X[edges].mean(1), X[F].mean(1), p['virtual']]
 sample.append(Q);masses.append(np.full(len(Q),1000./len(Q)))
XS=np.concatenate(sample);nmid=len(sample[0]);massS=np.concatenate(masses);js,ws=weights(XS,lo,n,h)
WS=coo_matrix((ws.ravel(),(np.repeat(np.arange(len(js)),4),js.ravel())),shape=(len(js),N)).tocsr()
# First generate independent material feasible initial field from measured
# source blend. Diagnostic rejected chart only contributes to comparison,
# never used as an adopted initial field.
B=[]
for bone,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
 path=Path('/tmp/atlas0530')/fn;assert H(path.read_bytes())==idmap[fn[:-4]]['sha256']
 rd=vtk.vtkSTLReader();rd.SetFileName(str(path));rd.Update();a0=rd.GetOutput();v=vtk_to_numpy(a0.GetPoints().GetData()).astype(float)
 V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(a0.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a0)
 q=rig[bone];rot=Rotation.from_quat(q['q']);bP=np.asarray(q['p'])/S;bR=np.asarray(q['rest'])/S
 M=nd.Mesh(V,F);reserve=np.zeros(len(XS));inside=((XS>=V.min(0))&(XS<=V.max(0))).all(1);res,_,_,flags,_=M.query(XS[inside],threads=4);assert not np.any((flags!=0)&(np.abs(res)>1e-6));reserve[inside]=np.maximum(-res,0)
 B.append((bone,V,F,rot,bP,bR,M,reserve))
def projBone(Y):
 P=WS@Y;rows=[];idsAll=[];ttAll=[];weightAll=[]
 for bone,V,F,rot,bP,bR,M,reserve in B:
  Q=rot.inv().apply(P-bP)+bR;ids=np.flatnonzero(((Q>=V.min(0)-.2)&(Q<=V.max(0)+.2)).all(1));d,f,bc,flag,_=M.query(Q[ids],threads=4);dep=np.maximum(-d,0)-reserve[ids];bad=(dep>.05);r=ids[bad];d0=d[bad];tr=V[F[f[bad]]];p0=np.einsum('ij,ijk->ik',bc[bad],tr);v0=Q[r]-p0;dr=v0/np.maximum(np.linalg.norm(v0,axis=1)[:,None],1e-14)*np.sign(d0)[:,None];delt=rot.apply(dr*np.maximum(dep[bad]-.025,0)[:,None])
  # Nearest local signed-depth gradient points towards the exterior.
  idsAll.append(r);ttAll.append(P[r]+delt);weightAll.append(massS[r]*(1+np.minimum(dep[bad],12))*np.where(r<nmid,1.,20.))
  rows.append(dict(bone=bone,queryCount=len(ids),violations=int((dep>.1).sum()),maxExtra=float(dep.max(initial=0)),severity=float(np.sum(np.maximum(dep-.05,0)**2)),midBad=int(((dep>.1)&(ids<nmid)).sum()),postBad=int(((dep>.1)&(ids>=nmid)).sum()),midSeverity=float(np.sum(np.maximum(dep[ids<nmid]-.05,0)**2)),ambiguous=int(((flag!=0)&(np.abs(d)>1e-6)).sum())))
 ids=np.concatenate(idsAll);return rows,ids,np.concatenate(ttAll),np.concatenate(weightAll)
def bm(rows):return sum(x['postBad']+x['ambiguous'] for x in rows),sum(x['midSeverity'] for x in rows),sum(x['midBad'] for x in rows)
tag='shared-preserve-boneguide2100-h6';Y=ref.copy();best=Y.copy();rr,*_=projBone(Y);bestKey=(assess(Y)['badTets']+assess(Y)['monoBad'],*bm(rr));history=[];print('initial best',bestKey,flush=True)
def commit(Y,q,r,outer):
 out=D/(tag+'.npz');np.savez_compressed(out,lo=lo,n=n,step=h,field=Y,referenceRotation=T,pinScapula=fixedGroups[0],pinHumerus=fixedGroups[1],posteriorFrozenNodes=zz['posteriorFrozenNodes'],locallyReleasedPosteriorNodes=release);(G/(tag+'.json')).write_text(json.dumps(dict(scope=__doc__,tag=tag,outer=outer,best=q,bone=r,history=history,fieldSHA=H(Y.tobytes()),fileSHA=H(out.read_bytes()),releaseReady=False),indent=2))
for outer in range(1):
 r,ids,tgt,ww0=projBone(Y);weight=min(.25,.015*(1.45**outer));stockwt=.0002
 W1=WS[ids];L1=W1.T@diags(ww0)@W1;rhs1=W1.T@(ww0[:,None]*tgt)
 LL=K0+stockwt*L+weight*L1+diags(np.full(N,mu));fac=splu(LL[free][:,free].tocsc());fixedTerm=LL[free][:,fixed]@ownerRef[fixed];B0=stockwt*rhs0+weight*rhs1+mu*ref;dual=np.zeros((len(ia),3,3))
 for it in range(1,81):
  A0=J(Y,ia,ib,h);C=projM(A0+dual);tar=(C-dual).transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=tar[:,i],minlength=N)-np.bincount(aa,weights=tar[:,i],minlength=N)for i in range(3)],1)+B0;Y[free]=fac.solve(rhs[free]-fixedTerm);Y[fixed]=ownerRef[fixed];dual+=J(Y,ia,ib,h)-C
  if it%40==0:
   q=assess(Y);rr,*_=projBone(Y);key=(q['badTets']+q['monoBad'],*bm(rr));history.append(dict(outer=outer,it=it,wt=weight,shape=q,bone=rr))
   # Save independent diagnostic snapshot even while material fails,
   # for separate local feasibility projection. Never adopt it.
   diag='shared-preserve-boneguide2100-h6-diagnostic'+str(it)
   np.savez_compressed(D/(diag+'.npz'),lo=lo,n=n,step=h,field=Y,referenceRotation=T,pinScapula=fixedGroups[0],pinHumerus=fixedGroups[1],posteriorFrozenNodes=zz['posteriorFrozenNodes'],locallyReleasedPosteriorNodes=release)
   (G/(diag+'.json')).write_text(json.dumps(dict(scope=__doc__,tag=diag,rawMaterial=q,bone=rr,key=key,releaseReady=False),indent=2))
   if bestKey is None or key<bestKey:
    bestKey=key;best=Y.copy();commit(best,q,rr,outer)
   print('shared bone',outer,it,'material',key[0],'postbad',key[1],'midSeverity',round(key[2],2),'midBad',key[3],'best',bestKey,'seconds',round(time.time()-ts),flush=True)
 # Restore best material-valid result if the new point guide made failed
 # material; contact failure guides remain diagnostic, not release.
 if bestKey[0]==0 and not good(assess(Y)):Y=best.copy()
 if time.time()-ts>480:break
for *_,M,reserve in B:M.close()
