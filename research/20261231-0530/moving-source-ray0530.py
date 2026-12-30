"""135-degree current moving five chart visual gap provenance. Source bone-local
ray evidence on immutable original muscle geometry, not anatomical
coverage or clinical attachment proof. Compare stock and prior analytic
trap buffer at the same measured high pose. Restrict claims to
CPU semantic bone pixels agreeing with actual coarse beige pixels."""
from pathlib import Path
src=Path('work0330/shoulder-source0330.py').read_text()
prefix=src[:src.index('roi=(320,155,450,235)')].replace("R=Path('/tmp/stock-trap0330')","R=Path('/tmp/stock-trap-high0330')").replace("OUT=D/'results';IMG=Path('work0300/actual-coupled')","OUT=Path('work0530/results');IMG=Path('work0500/actual-moving')")
exec(compile(prefix,'source projection','exec'))
# Additional torso bones act as occluders; atlas coordinates are verified
# against the same pinned upstream source. Main attribution remains only
# scapula/humerus/clavicle; no unrendered CPU labels used as actual proof.
import re
html=(D/'repo/index.html').read_text();manifest=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));extraIds={z['id']:z['file'][:-4]for z in manifest};boneIds.update(extraIds);assert len(boneIds)==82
# Large ROI that includes the visibly distorted shoulder around scapula.
roi=(290,100,520,300);rows=[];witness=[];cache={};weights={q['id']:np.fromfile(R/'reference'/q['files']['weights']['name'],'<f4') for q in sr['source']}
for j in [6,9]:
 frame=rr['frames'][j];a=frame['angle'];yaw=frame['yaw'];c=frame['camera'];rg=frame['bones'];assert a==135;pose=next(x for x in sr['poses']if x['angle']==a);assert rg==pose['meta']['bones'];assert rr['frames'][j+2]['camera']==c and rr['frames'][j+2]['bones']==rg
 layers=[];names=[];verts={};identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
 # Raster all relevant bones, including cervical/thoracic/ribs whose source
 # body bones may occlude the oblique shoulder view. Bone triangles remain
 # separate from muscles, no visibility claims for mismatched pixels.
 for k in boneIds:
  vx,ff=read_bone(k);vv=trans(vx,rg.get(k,identity));names.append(k);verts[k]=(vv,ff);layers.append(raster(vv*S,ff,roi,c))
 for p in sr['source']:
  k=p['id'];vv=rd(R,pose['files'][k],'<f4');ff=rd(R/'reference',p['files']['faces'],'<u4');names.append(k);verts[k]=(vv.astype(float)/S,ff);layers.append(raster(vv,ff,roi,c))
 trapIndex=names.index('v59TrapUpper');hv=np.fromfile(D/'results/ribcurl-cut-12-4-135.f32','<f4').reshape(-1,3);hist=raster(hv,F,roi,c);allD=np.stack([q[1]for q in layers]);stockID=np.argmax(allD,axis=0);stockValid=np.isfinite(allD.max(0));allD[trapIndex]=hist[1]
 # Substitute every exact prior moving chart buffer. Camera and actual upload
 # receipts are already byte verified separately.
 shas={x['kind']:x['positionSHA']for x in rr['uploads']if x['angle']==135 and 'moving'in x['modes']}
 assert H(hv.tobytes())==shas['v59TrapUpper']
 for k0 in ['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower']:
  i0=names.index(k0);v0=np.fromfile(Path('work0500/results')/f'{k0}-chartbest-135.f32','<f4').reshape(-1,3);assert H(v0.tobytes())==shas[k0];ff=verts[k0][1];allD[i0]=raster(v0,ff,roi,c)[1];verts[k0]=(v0.astype(float)/S,ff)
 histID=np.argmax(allD,axis=0);histValid=np.isfinite(allD.max(0))
 stockB=(stockID<82)&stockValid;histB=(histID<82)&histValid;mainB=(histID<3)&histValid;newB=mainB&~stockB
 ims=[]
 for i in [j,j+2]:
  z=np.array(Image.open(IMG/f'trap-compare-{i}.png').convert('RGBA'));assert H(z[::-1].tobytes())==rr['frames'][i]['capture']['sha'];ims.append(z[roi[1]:roi[3],roi[0]:roi[2]])
 masks=[beige(q)for q in ims];maskNew=masks[1]&~masks[0];row={'angle':a,'yaw':yaw,'roi':roi,'actualStockBeige':int(masks[0].sum()),'actualHistoricalBeige':int(masks[1].sum()),'actualNewBeige':int(maskNew.sum()),'actualRemovedBeige':int((masks[0]&~masks[1]).sum()),'cpuStockBone':int(stockB.sum()),'cpuHistoricalBone':int(histB.sum()),'cpuMainBone':int(mainB.sum()),'cpuMainBoneActualBeige':int((mainB&masks[1]).sum()),'cpuNewMainBone':int(newB.sum()),'cpuStockByBone':{k:int(((stockID==i)&stockB).sum())for i,k in enumerate(names[:82])if ((stockID==i)&stockB).any()},'cpuHistByBone':{k:int(((histID==i)&histB).sum())for i,k in enumerate(names[:82])if ((histID==i)&histB).any()},'newPreviousLayer':dict(collections.Counter(names[i]for i in stockID[newB]))}
 for label,cp,mask in [('stock',stockB,masks[0]),('hist',histB,masks[1])]:
  row[label+'Precision']=float((cp&mask).sum()/max(cp.sum(),1));row[label+'Recall']=float((cp&mask).sum()/max(mask.sum(),1))
 print('COMPOSITE',row,flush=True)
 # Only analyze actual coarse-beige pixels agreeing with a main-bone CPU
 # label and report validity separately. No ray inference on mismatched.
 for bidx,k in enumerate(names[:3]):
  pix=np.argwhere((histID==bidx)&mainB&masks[1]);p0=[];posed=[]
  if not len(pix):continue
  for iy,ix in pix:
   fi=int(layers[bidx][0][iy,ix]);bb=layers[bidx][2][iy,ix];p=np.sum(verts[k][0][verts[k][1][fi]]*bb[:,None],axis=0);posed.append(p);p0.append(inv(p,rg[k]))
  p0=np.array(p0);posed=np.array(posed);direction=Rotation.from_quat(rg[k]['q']).inv().apply(basis(c)[2]);best=np.full(len(pix),np.inf);which=np.full(len(pix),'',dtype='<U32');face=np.full(len(pix),-1,int);bar=np.zeros((len(pix),3));trapDist=np.full(len(pix),np.inf)
  for name,(v,g)in src.items():
   ray=Rays(v,g,direction)
   for ii,p in enumerate(p0):
    h=ray.trace(p)
    if h and name=='v59TrapUpper':trapDist[ii]=h[0][0]
    if h and h[0][0]<best[ii]:best[ii]=h[0][0];which[ii]=name;face[ii]=h[0][1];bar[ii]=h[0][2]
  dd=[];locs={};hitStats=[]
  for i in np.flatnonzero(np.isfinite(best)):
   name=which[i];v,g=src[name];f=g[face[i]];ba=bar[i];sourcePt=np.sum(v[f]*ba[:,None],axis=0);target=trans(sourcePt,rg[k]);V=hv.astype(float)/S if name=='v59TrapUpper'else verts[name][0];cur=np.sum(V[f]*ba[:,None],axis=0);delta=target-cur;z=basis(c)[2];axial=float(delta@z);transverse=float(np.linalg.norm(delta-axial*z));m0=C[f].tolist()if name=='v59TrapUpper'else ((weights[name][f]==0)|(weights[name][f]==1)).astype(int).tolist();iy,ix=pix[i]
   e={'angle':a,'yaw':yaw,'pixel':[int(iy+roi[1]),int(ix+roi[0])],'bone':k,'newCpuBone':bool(newB[iy,ix]),'actualNewBeige':bool(maskNew[iy,ix]),'priorLayer':names[int(stockID[iy,ix])],'sourceFirstMm':float(best[i]),'firstMuscle':name,'sourceTrapFirstMm':float(trapDist[i])if np.isfinite(trapDist[i])else None,'sourceFace':int(face[i]),'sourceBary':ba.tolist(),'sourcePointMm':sourcePt.tolist(),'currentPointMm':cur.tolist(),'boneRigidTargetMm':target.tolist(),'targetDisplacementMm':float(np.linalg.norm(delta)),'transverseMm':transverse,'depthDeltaMm':axial,'ownerFlagsOrClasses':m0,'sourceWeights':weights[name][f].tolist()if name!='v59TrapUpper'else None}
   if best[i]<=20:
    if name not in locs:locs[name]=locator(v,g)
    poly,loc=locs[name];t=vtk.reference(0.);sub=vtk.reference(0);cell=vtk.reference(0);qq=[0.,0.,0.];uv=[0.,0.,0.];ok=loc.IntersectWithLine((p0[i]+direction*1e-5).tolist(),(p0[i]+direction*60).tolist(),1e-9,t,qq,uv,sub,cell);qf=float(np.dot(np.asarray(qq)-p0[i],direction))if ok else None;e['vtkFirstMm']=qf;e['vtkErrorMm']=abs(qf-best[i])if qf is not None else None
   witness.append(e);hitStats.append(e)
  s={'bone':k,'cpuActualAgreePixels':len(pix),'sourceAny60':int(np.isfinite(best).sum()),'upperTrapAny60':int(np.isfinite(trapDist).sum()),'upperTrapWithin20':int((trapDist<=20).sum()),'sourceAnyWithin20':int((best<=20).sum()),'firstByThreshold':{str(d):dict(collections.Counter(which[best<=d].tolist()))for d in (3,5,10,20,60)},'firstStatsWithin20':{}}
  for name in sorted(set(which[best<=20])):
   es=[e for e in hitStats if e['firstMuscle']==name and e['sourceFirstMm']<=20];s['firstStatsWithin20'][name]={'count':len(es),'newCpuActualBeige':sum(e['newCpuBone']and e['actualNewBeige']for e in es),'fullyFreeSource':sum(not any(e['ownerFlagsOrClasses'])for e in es),'sourceDistanceQuantilesMm':np.quantile([e['sourceFirstMm']for e in es],[0,.25,.5,.75,1]).tolist(),'targetDisplacementQuantilesMm':np.quantile([e['targetDisplacementMm']for e in es],[0,.25,.5,.75,1]).tolist(),'vtkVerified':sum(e.get('vtkFirstMm')is not None for e in es),'vtkMaxErrorMm':max((e['vtkErrorMm']for e in es if e.get('vtkErrorMm')is not None),default=0)}
  row.setdefault('raySummary',[]).append(s);print('SOURCE',yaw,s,flush=True)
 rows.append(row)
 # visualization of valid main-bone pixels, source attribution separately
 z=ims[1][:,:,:3].copy();mm=mainB&masks[1];z[mm]=(z[mm]*.45+np.array([0,190,210])*.55).astype('u1');Image.fromarray(z).resize(((roi[2]-roi[0])*2,(roi[3]-roi[1])*2)).save(OUT/f'moving-gap-attribution-{yaw}.png')
 (OUT/'moving-source-ray0530.json').write_text(json.dumps({'scope':'Current moving five actual 135 degree source ray provenance; coarse beige and CPU semantic agreement only. No medical coverage proof.','rows':rows,'witnesses':witness,'releaseReady':False},indent=2))
