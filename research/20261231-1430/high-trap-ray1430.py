"""High-elevation shoulder shape provenance, not a segmentation or
clinical rule. Same actual WebKit frames, source bound bone rays, CPU
front layer attribution and exact common-chart source evaluation."""
from pathlib import Path
import importlib.util,sys
s=Path('research/20261231-0330/shoulder-source0330.py').read_text().split('roi=(320,155,450,235)')[0]
s=s.replace("D=Path('work0330');R=Path('/tmp/stock-trap0330');A=D/'payload';OUT=D/'results';IMG=Path('work0300/actual-coupled')","D=Path('../grid1400');R=Path('/tmp/stock-component1000');A=D/'trap';OUT=D/'actual-trap-result';IMG=OUT")
s=s.replace("json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1])","json.load(open('research/20261231-0330/atlas-receipt0330.json'))")
exec(compile(s,'ray-src','exec'))
tag='trap-ambient-h24-p001-w0-boneguard-neighbor';O=D/(tag+'-part');q=json.load(open(O/'receipt.json'));V=np.fromfile(O/'trap-decoded.bin','<f8').reshape(-1,3);FF=np.fromfile(O/'trap-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(O/'trap-parents.bin','<u4');XX=np.fromfile(O/'trap-source-mm.bin','<f8').reshape(-1,3);assert H(V.tobytes())==q['decodedSHA']and H(FF.tobytes())==q['facesSHA']and H(pa.tobytes())==q['parentSHA']and H(XX.tobytes())==q['sourceMmSHA']
z=np.load(D/(tag+'.npz'));sp=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(sp);sp.loader.exec_module(g)
def field(p):
 j,w=g.weights(np.asarray(p).reshape(-1,3),z['lo'],z['n'],float(z['step']));return np.einsum('ij,ijk->ik',w,z['field'][j])
roi=(315,135,485,263);rows=[];wits=[];cache={};summary=[];targets=[]
for ix in [0,15]:
 a=rr['frames'][ix]['angle'];yaw=rr['frames'][ix]['yaw'];c=rr['frames'][ix]['camera'];rg=rr['frames'][ix]['bones'];pose=next(x for x in sr['poses']if x['angle']==a);assert rg==pose['meta']['bones']
 assert rr['frames'][ix+4]['camera']==c and rr['frames'][ix+4]['bones']==rg
 layers=[];names=[];verts={}
 for k,(vx,ff)in bone.items():
  vv=trans(vx,rg[k]);names.append(k);verts[k]=(vv,ff);layers.append(raster(vv*S,ff,roi,c))
 for p in sr['source']:
  k=p['id'];vv=rd(R,pose['files'][k],'<f4');ff=rd(R/'reference',p['files']['faces'],'<u4');names.append(k);verts[k]=(vv.astype(float)/S,ff);layers.append(raster(vv,ff,roi,c))
 trapIndex=names.index('v59TrapUpper');newLayer=raster(V,FF,roi,c);allD=np.stack([q[1]for q in layers]);stockID=np.argmax(allD,axis=0);stockValid=np.isfinite(allD.max(0));allD[trapIndex]=newLayer[1];newID=np.argmax(allD,axis=0);newValid=np.isfinite(allD.max(0));stockB=(stockID<3)&stockValid;newB=(newID<3)&newValid
 exposed=newB&(stockID==trapIndex)&stockValid;covered=stockB&(newID==trapIndex)&newValid
 ims=[]
 for i in [ix,ix+4]:
  im=np.array(Image.open(IMG/f'trap-compare-{i}.png').convert('RGBA'));assert H(im[::-1].tobytes())==rr['frames'][i]['capture']['sha'];ims.append(im[roi[1]:roi[3],roi[0]:roi[2]])
 masks=[beige(i)for i in ims];actualEx=masks[1]&~masks[0];actualCov=masks[0]&~masks[1]
 row={'angle':a,'yaw':yaw,'ROI':roi,'stockCPUBone':int(stockB.sum()),'newCPUBone':int(newB.sum()),'newExposedFromTrap':int(exposed.sum()),'newCoveredByTrap':int(covered.sum()),'actualExposedBeige':int(actualEx.sum()),'actualRemovedBeige':int(actualCov.sum()),'newExposedSupportedByRaw':int((exposed&actualEx).sum()),'newCoveredSupportedByRaw':int((covered&actualCov).sum()),'CPUStockBoneVsBeigeOverlap':int((stockB&masks[0]).sum()),'CPUNewBoneVsBeigeOverlap':int((newB&masks[1]).sum())}
 for label,mask,raw,bid in [('newlyExposed',exposed,actualEx,newID),('newlyCovered',covered,actualCov,stockID)]:
  local=[]
  for iy,jx in np.argwhere(mask):
   k=names[int(bid[iy,jx])];bi=names.index(k);fi=int(layers[bi][0][iy,jx]);bb=layers[bi][2][iy,jx];p=np.sum(verts[k][0][verts[k][1][fi]]*bb[:,None],axis=0);p0=inv(p,rg[k]);direction=Rotation.from_quat(rg[k]['q']).inv().apply(basis(c)[2]);key=(a,k)
   if key not in cache:cache[key]=Rays(X,F,direction)
   hits=cache[key].trace(p0);vh=vtkfirst(p0,direction)
   match=(not hits)==(vh is None);delta=None if not hits or vh is None else abs(hits[0][0]-vh)
   t={'angle':a,'kind':label,'pixel':[int(iy+roi[1]),int(jx+roi[0])],'bone':k,'boneTriangle':fi,'boneBary':bb.tolist(),'sourceBonePointMm':p0.tolist(),'sourceDirection':direction.tolist(),'actualPixelSupports':bool(raw[iy,jx]),'sourceTrapCrossings':len(hits),'sourceFirstMm':None,'vtkFirstMm':vh,'vtkLabelMatch':bool(match),'vtkDistanceErrorMm':delta}
   if label=='newlyCovered':
    child=int(newLayer[0][iy,jx]);par=int(pa[child]);bc=newLayer[2][iy,jx];ps=np.sum(XX[FF[child]]*bc[:,None],axis=0);py=np.sum(V[FF[child]]*bc[:,None],axis=0)/S
    t.update(candidateChild=child,candidateParent=par,candidateParentOwners=C[F[par]].tolist(),candidateSourceMm=ps.tolist(),candidateActualMm=py.tolist(),candidateDistanceFromBoneMm=float(np.linalg.norm(py-p)),candidateVsBoneTransportMm=float(np.linalg.norm(py-trans(ps,rg[k]))))
   if hits:
    d,ti,b=hits[0];b=np.array(b);sourcePt=np.sum(X[F[ti]]*b[:,None],axis=0);target=trans(sourcePt,rg[k]);cur=field(sourcePt)[0];t.update(sourceFirstMm=d,sourceTriangle=int(ti),sourceBary=b.tolist(),sourceOwners=C[F[ti]].tolist(),sourcePointMm=sourcePt.tolist(),transportTargetMm=target.tolist(),currentPointMm=cur.tolist(),targetDisplacementMm=float(np.linalg.norm(target-cur)),cameraDepthDifferenceMm=float(np.dot(target-cur,basis(c)[2])))
   local.append(t)
  wits.extend(local)
  for k in names[:3]:
   w=[t for t in local if t['bone']==k];hit=[t for t in w if t['sourceTrapCrossings']];near=[t for t in hit if t['sourceFirstMm']<=20];free=[t for t in near if not any(t['sourceOwners']) and t['actualPixelSupports']]
   rr0={'angle':a,'kind':label,'bone':k,'pixels':len(w),'rawSupported':sum(t['actualPixelSupports']for t in w),'sourceHits60Mm':len(hit),'sourceHits20Mm':len(near),'rawSupportedFullyFree20Mm':len(free),'allVtkLabelsMatch':all(t['vtkLabelMatch']for t in w),'vtkMaxDistanceErrorMm':max([t['vtkDistanceErrorMm']for t in hit if t['vtkDistanceErrorMm'] is not None]or[0]),'candidateFullyFreeParentRawSupported':sum(t['actualPixelSupports'] and not any(t.get('candidateParentOwners',[1]))for t in w)}
   summary.append(rr0)
   if label=='newlyExposed':targets.extend(free)
 rows.append(row)
 print('high visual',row,flush=True);print([u for u in summary if u['angle']==a and u['pixels']],flush=True)
 out=ims[1][:,:,:3].copy();out[exposed]=(out[exposed]*.4+np.array([0,220,255])*.6).astype('u1');out[covered]=(out[covered]*.4+np.array([255,180,0])*.6).astype('u1');Image.fromarray(out).resize((510,384)).save(OUT/f'high-ray-{a}.png')
(OUT/'high-ray1430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'summary':summary,'targetCount':len(targets),'witnesses':wits,'releaseReady':False},indent=2))
(OUT/'high-ray-targets1430.json').write_text(json.dumps({'scope':'Source-supported newly exposed points with free source triangle; target is tentative bone-local transport, not new pin.','rows':targets,'releaseReady':False},indent=2))
