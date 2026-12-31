"""Read-only source-ray evidence for genuinely changed shoulder pixels
(8 actual WebKit matched yaws). Only source-supported <=20 mm rays whose
prior front layer was upper or middle trapezius; independent CPU front
layers and coarse beige mask. Targets are soft bone-transported research
guides, never new attachments or clinical requirements."""
from pathlib import Path
s=Path('research/20261231-1730/yaw-layer-attribution1730.py').read_text().split('colors=np.array')[0];exec(compile(s,'layer-source','exec'))
# source raw topology
M0=D/'neighbor-raw1430';mrec=next(r for r in sr['source'] if r['id']=='v59TrapMiddle')
XM=np.fromfile(M0/'v59TrapMiddle-rest64.bin','<f8').reshape(-1,3)/S
FM=np.fromfile(M0/'v59TrapMiddle-faces.bin','<u4').reshape(-1,3)
mw=rd(R/'reference',mrec['files']['weights'],'<f4').ravel() if False else np.fromfile(R/'reference'/mrec['files']['weights']['name'],'<f4')
assert H(mw.tobytes())==mrec['files']['weights']['sha']
MPA=np.fromfile(M0/'v59TrapMiddle-parent.bin','<u4');MO=(mw[MPA]==1).astype('u1')
raw={'v59TrapUpper':(X,F,C),'v59TrapMiddle':(XM,FM,MO)}
locators={k:locator(x,f) for k,(x,f,_) in raw.items()}
report=[];witnesses=[];manualErrors=[]
for ix,yaw in enumerate([315,270,225,180,135,90,45,0]):
 a,b=rr['frames'][2*ix:2*ix+2];c=a['camera'];A,B=[np.array(Image.open(out/f'trap-compare-{j}.png').convert('RGBA')) for j in (2*ix,2*ix+1)]
 diff=np.any(A!=B,axis=2);yy,xx=np.where(diff);roi=(max(0,int(xx.min())-24),max(0,int(yy.min())-24),min(A.shape[1],int(xx.max())+25),min(A.shape[0],int(yy.max())+25));x0,y0,x1,y1=roi
 ls=[fast(*base[k],roi,c)for k in names];Z=np.stack([x[1]for x in ls]);V=Z.copy()
 for k,v in P.items():V[names.index(k)]=fast(*v,roi,c)[1]
 i0=Z.argmax(0);i1=V.argmax(0);v0=np.isfinite(Z.max(0));v1=np.isfinite(V.max(0));valid=(i1<3)&v1&~((i0<3)&v0)&v0&beige(B[y0:y1,x0:x1])&~beige(A[y0:y1,x0:x1]);rows=[]
 for iy,jx in np.argwhere(valid):
  bk=names[int(i1[iy,jx])];mk=names[int(i0[iy,jx])]
  if mk not in raw:continue
  bi=names.index(bk);fi=int(ls[bi][0][iy,jx]);wb=ls[bi][2][iy,jx];vp,ff=base[bk]
  p=wb@vp[ff[fi]]/S;p0=inv(p,rg[bk]);d=Rotation.from_quat(rg[bk]['q']).inv().apply(basis(c)[2]);xx,f,owners=raw[mk];l=locators[mk][1]
  hit=vtk.reference(0.);sub=vtk.reference(0);cell=vtk.reference(0);q=[0.,0.,0.];uv=[0.,0.,0.]
  ok=l.IntersectWithLine((p0+d*1e-5).tolist(),(p0+d*60).tolist(),1e-9,hit,q,uv,sub,cell)
  row=dict(yaw=yaw,pixel=[int(jx+x0),int(iy+y0)],bone=bk,muscle=mk,sourceFirstMm=None)
  if ok:
   j=int(cell);v=np.asarray(q);bary=np.array([1-uv[0]-uv[1],uv[0],uv[1]])
   err=float(np.linalg.norm(bary@xx[f[j]]-v));assert err<1e-5,(err,mk)
   length=float(np.dot(v-p0,d));own=owners[f[j]].tolist();target=trans(v[None],rg[bk])[0]
   row.update(sourceFirstMm=length,sourceParent=j,sourceBary=bary.tolist(),sourceOwners=own,sourceMm=v.tolist(),targetMm=target.tolist(),bonePointMm=p.tolist(),cameraDirection=basis(c)[2].tolist(),free=not any(own))
   # Every 50th source hit independently compare exact projected ray routine.
   if len(witnesses)%50==0:
    ra=Rays(xx,f,d).trace(p0)
    if ra:manualErrors.append(abs(ra[0][0]-length))
    else:manualErrors.append(None)
  rows.append(row);witnesses.append(row)
 summary=[]
 for k in raw:
  for boneid in bone:
   w=[r for r in rows if r['muscle']==k and r['bone']==boneid];q=[r for r in w if r['sourceFirstMm'] is not None];short=[r for r in q if r['sourceFirstMm']<=20];free=[r for r in short if r['free']]
   if w:summary.append(dict(muscle=k,bone=boneid,changedPixels=len(w),sourceHits=len(q),short=len(short),shortFree=len(free),uniqueFreeParents=len(set(r['sourceParent']for r in free))))
 report.append(dict(yaw=yaw,rows=summary));print(report[-1],flush=True)
assert all(e is not None and e < 1e-5 for e in manualErrors),manualErrors
targets=[r for r in witnesses if r['sourceFirstMm'] is not None and r['sourceFirstMm']<=20 and r['free']]
rec=dict(scope=__doc__,rows=report,rawWitnesses=len(witnesses),targets=len(targets),manualChecks=len(manualErrors),manualMaxMm=max(manualErrors,default=0),releaseReady=False)
(out/'multiview-ray-summary1730.json').write_text(json.dumps(rec,indent=2))
import gzip
with gzip.open(out/'multiview-ray-targets1730.json.gz','wt')as f:json.dump({'scope':__doc__,'rows':targets,'releaseReady':False},f)
print('total',len(witnesses),len(targets),rec['manualChecks'],flush=True)
