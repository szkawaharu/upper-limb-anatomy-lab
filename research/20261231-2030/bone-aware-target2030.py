"""Pointwise bone-aware soft target from the checked posterior source
field toward historical stock guide, or another diagnostic material
field. Compute contiguous safe fraction along each source point path
using immutable atlas bone transforms and unchanged source reserve.
The target is NOT a material map, not a clinical attachment statement,
not an accepted seed. A later constrained chart fit must independently
pass exact source/owner/material, all82 surface, mixed, and real rendering.
"""
from pathlib import Path
import sys,os,json,hashlib,time,numpy as np
from scipy.spatial.transform import Rotation
# Use verified current raw source/virtual source, chart and bone reader.
src=Path('research/20261231-1930/deltpost-adaptive1930.py').read_text()
src=src[:src.index('P0=pos(Y)')].replace("tag=seed+'-adaptive1930'","tag=seed+'-bone-guide2030'")
exec(compile(src,'source-bone-target','exec'))
G=Path('../grid2030');G.mkdir(exist_ok=True)
mode=os.environ.get('TARGET_MODE','stock');targetTag=os.environ.get('TARGET_DIAGNOSTIC','deltpost-a135-h12-mix0.85-1900')
Xall=np.r_[X,c];j0,w0=g.weights(Xall,lo,n,h);P0all=np.einsum('ij,ijk->ik',w0,Y[j0]);owner=np.r_[C,w==1];assert C.sum()==558 and (w==1).sum()==235
if mode=='stock':T0=np.r_[t.Y,v]
else:
 z1=np.load(D/(targetTag+'.npz'));jj1,ww1=g.weights(Xall,z1['lo'],z1['n'],float(z1['step']));T0=np.einsum('ij,ijk->ik',ww1,z1['field'][jj1])
T0[owner]=P0all[owner];D0=T0-P0all;steps=int(os.environ.get('TARGET_STEPS','20'));A=np.linspace(0,1,steps+1);alpha=np.ones(len(Xall));limit=np.full(len(Xall),-1,np.int16);firstDepth=np.zeros(len(Xall));allrows=[];meshrows=[]
def readbone(b,fn):
 path=Path('/tmp/atlas0530')/fn;assert H(path.read_bytes())==idmap[fn[:-4]]['sha256'];rr=vtk.vtkSTLReader();rr.SetFileName(str(path));rr.Update();a=rr.GetOutput();v0=vtk_to_numpy(a.GetPoints().GetData()).astype(float);vv=np.c_[-(v0[:,0]+14),1.70/S+v0[:,2]-1341,v0[:,1]+72+.08/S];ff=vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a);rot=Rotation.from_quat(rig[b]['q'])if b in rig else Rotation.identity();p=np.array(rig[b]['p'])/S if b in rig else np.zeros(3);rest=np.array(rig[b]['rest'])/S if b in rig else np.zeros(3);return vv,ff,rot,p,rest
margin=float(os.environ.get('TARGET_MARGIN','.085'));ts=time.time()
for bid,(b,fn) in enumerate(bones.items()):
 V,Fb,rot,bp,rest=readbone(b,fn);low=V.min(0)-.1;high=V.max(0)+.1
 Q0=rot.inv().apply(P0all-bp)+rest;Q1=rot.inv().apply(T0-bp)+rest
 # Conservative segment AABB broad phase (not just endpoints near bone).
 ids=np.flatnonzero(((np.minimum(Q0,Q1)<=high)&(np.maximum(Q0,Q1)>=low)).all(1))
 if not len(ids):allrows.append(dict(bone=b,candidates=0));continue
 M=nd.Mesh(V,Fb);dsrc,_,_,fl,_=M.query(Xall[ids],threads=3);d0,_,_,f0,_=M.query(Q0[ids],threads=3)
 assert not np.any(((fl!=0)&(np.abs(dsrc)>1e-6))|((f0!=0)&(np.abs(d0)>1e-6))),(b,np.unique(fl),np.unique(f0))
 reserve=np.maximum(-dsrc,0);initial=np.maximum(-d0,0)-reserve;lim=np.maximum(margin,initial+.000001)
 reached=np.ones(len(ids),bool);frac=np.ones(len(ids));depth0=np.zeros(len(ids));badAtTarget=0;minSafe=0.;risk=0
 # Stop at first unsafe sample, do not accept later disconnected free segment.
 for z0 in A[1:]:
  jj=np.flatnonzero(reached)
  if not len(jj):break
  qp=Q0[ids[jj]]+z0*(Q1[ids[jj]]-Q0[ids[jj]]);dd,_,_,flag,_=M.query(qp,threads=3);dep=np.maximum(-dd,0)-reserve[jj];bad=(dep>lim[jj])|((flag!=0)&(np.abs(dd)>1e-6))
  jbad=jj[bad]
  if len(jbad):
   # Bisect the last safe interval for local resolution; sampling remains
   # diagnostic, no assertion of continuous bone safety between samples.
   lo0=np.full(len(jbad),z0-1/steps);hi0=np.full(len(jbad),z0)
   for it in range(7):
    md=(lo0+hi0)*.5;Qm=Q0[ids[jbad]]+md[:,None]*(Q1[ids[jbad]]-Q0[ids[jbad]]);dm,_,_,fm,_=M.query(Qm,threads=3);em=np.maximum(-dm,0)-reserve[jbad];bm=(em>lim[jbad])|((fm!=0)&(np.abs(dm)>1e-6));hi0[bm]=md[bm];lo0[~bm]=md[~bm]
   frac[jbad]=lo0;depth0[jbad]=dep[bad];reached[jbad]=False;risk+=len(jbad)
  if z0==1:badAtTarget=int(bad.sum())
 keep=frac<alpha[ids];alpha[ids[keep]]=frac[keep];limit[ids[keep]]=bid;firstDepth[ids[keep]]=depth0[keep]
 allrows.append(dict(bone=b,candidates=len(ids),blocked=int((frac<1).sum()),firstUnsafeMaxMm=float(depth0.max(initial=0)),minFraction=float(frac.min(initial=1)),initialMaxExtraMm=float(initial.max(initial=0)),rawBlocked=int(((frac<1)&(ids<len(X))).sum()),virtualBlocked=int(((frac<1)&(ids>=len(X))).sum())))
 if risk:print(b,'candidate',len(ids),'blocked',risk,'fraction min',round(frac.min(),4),'sec',round(time.time()-ts),flush=True)
 M.close()
# A small fraction reduction is deliberate target reserve, never a relaxed gate.
alpha=np.maximum(0,alpha-np.where(alpha<1,.01,0));alpha[owner]=1.
target=P0all+alpha[:,None]*D0;assert np.array_equal(target[owner],P0all[owner])
def rms(v):return float(np.sqrt(np.mean(np.sum(v*v,axis=1))))
weights0=np.r_[w[parent],w];summary=[]
for name,group in [('raw',np.arange(len(Xall))<len(X)),('virtual',np.arange(len(Xall))>=len(X))]:
 for lo0,hi0 in [(0,.15),(.15,.4),(.4,.85),(.85,1.00001)]:
  m0=group&(weights0>=lo0)&(weights0<hi0)
  if m0.any():summary.append(dict(group=name,guideRange=[lo0,hi0],count=int(m0.sum()),complete=int((alpha[m0]>=.999999).sum()),fractionQuantiles=np.quantile(alpha[m0],[0,.1,.25,.5,.75,.9,1]).tolist(),startStockRMSMm=rms(D0[m0]),targetStockRMSMm=rms(T0[m0]-target[m0])))
out=G/(tag+'-'+mode+'.npz');np.savez_compressed(out,target=target,alpha=alpha,limitBone=limit,source=Xall,reference=P0all,stock=T0,owner=owner);meta=dict(scope=__doc__,seed=seed,mode=mode,targetDiagnostic=targetTag if mode!='stock'else None,marginMm=margin,steps=steps,rawCount=len(X),virtualCount=len(c),overallRawStartRMSMm=rms(D0[:len(X)]),overallRawTargetRMSMm=rms(T0[:len(X)]-target[:len(X)]),blockedPoints=int((alpha<1).sum()),summary=summary,bones=allrows,fieldSHA=H(Y.tobytes()),targetSHA=H(target.tobytes()),fileSHA=H(out.read_bytes()),seconds=time.time()-ts,releaseReady=False)
(G/(tag+'-'+mode+'.json')).write_text(json.dumps(meta,indent=2));print(json.dumps({k:v for k,v in meta.items()if k not in ['bones','summary']}),flush=True)
