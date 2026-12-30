"""CPU diagnostic of candidate visible shoulder silhouette. Calibration same
actual WebKit 315 camera and actual stock/historical RGBA masks. Candidate CPU
is not actual browser or medical acceptance."""
from pathlib import Path
D=Path('work0330');code=(D/'shoulder-source0330.py').read_text();exec(compile(code[:code.index('roi=(320,155,450,235)')],'same actual camera raster','exec'))
roi=(320,135,470,250);fx0,fy0,fx1,fy1=(335,157,403,203);x0,y0,x1,y1=roi;flap=np.s_[fy0-y0:fy1-y0,fx0-x0:fx1-x0]
target=json.load(open(OUT/'shoulder-targets0330.json'))['rows'];rows=[]
for a,j in [(30,0),(60,6)]:
 c=rr['frames'][j]['camera'];rg=rr['frames'][j]['bones'];pose=next(x for x in sr['poses']if x['angle']==a);names=[];layers=[];verts={}
 for k,(V,FF)in bone.items():
  names.append(k);v=trans(V,rg[k]);layers.append(raster(v*S,FF,roi,c))
 for p in sr['source']:
  k=p['id']
  if k=='v59TrapUpper':continue
  names.append(k);vv=rd(R,pose['files'][k],'<f4');ff=rd(R/'reference',p['files']['faces'],'<u4');layers.append(raster(vv,ff,roi,c))
 bgD=np.stack([x[1]for x in layers]);bgID=np.argmax(bgD,axis=0);bgZ=bgD.max(0)
 def raster_mode(v,f):
  I,Z,B=raster(v,f,roi,c);lid=np.where(Z>bgZ,len(names),bgID);dep=np.maximum(Z,bgZ);fg=np.isfinite(dep);boneMask=(lid<3)&fg;return lid,dep,fg,boneMask
 p=next(p for p in sr['source']if p['id']=='v59TrapUpper');v=rd(R,pose['files']['v59TrapUpper'],'<f4');f=rd(R/'reference',p['files']['faces'],'<u4');stock=raster_mode(v,f);hist=raster_mode(np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3),F)
 originalFlap=stock[2]&~hist[2];baseSupport=[x for x in target if x['angle']==a and x['yaw']==315]
 def measure(name,z):
  lid,d,fg,bm=z;row={'angle':a,'mode':name,'foreground':int(fg.sum()),'boneCount':int(bm.sum()),'newBoneVsHistorical':int((bm&~hist[3]).sum()),'removedBoneVsHistorical':int((hist[3]&~bm).sum()),'originalFlapPixels':int(originalFlap[flap].sum()),'originalFlapResidual':int((originalFlap&fg)[flap].sum()),'newForegroundVsHistoricalFlapROI':int((fg&~hist[2])[flap].sum()),'histBoneTargetStillExposed':sum(bool(bm[x['pixel'][0]-y0,x['pixel'][1]-x0])for x in baseSupport),'histSourceTargetCount':len(baseSupport)}
  # roughness of top silhouette within fixed flap columns (contiguous visible).
  patch=fg[:,fx0-x0:fx1-x0];top=np.argmax(patch,axis=0);valid=patch.any(0);top=top.astype(float);top[~valid]=np.nan;dd=np.diff(top,n=2);row['topContourSecondDifferenceL1']=float(np.nansum(np.abs(dd)));return row
 rows.extend([measure('stock',stock),measure('historical',hist)])
 candidates=[]
 for p in sorted(OUT.glob(f'slab-{a}-*.f32')):candidates.append(p)
 for p in sorted(OUT.glob(f'fixedslab-*-{a}.f32')):candidates.append(p)
 for p in sorted(OUT.glob(f'dynslab-*-{a}.f32')):candidates.append(p)
 for k in ('native-cot-linear','native-cot-dqs'):candidates.append(OUT/f'{k}-{a}.f32')
 selected=[]
 # capture all candidates numeric CPU; create montage for core visually favorable fields.
 for p in candidates:
  if not p.exists():continue
  v=np.fromfile(p,'<f4').reshape(-1,3);z=raster_mode(v,F);row=measure(p.stem,z);rows.append(row);print(row,flush=True)
  if p.stem in (f'slab-{a}-centers-curl',f'slab-{a}-optimal-poisson',f'fixedslab-0-{a}',f'dynslab-fixed-free-centroid-{a}'):
   # simple colored semantic CPU silhouette (no simulated photorealism).
   col=np.full(z[2].shape+(3,),[14,23,37],np.uint8);col[z[2]]=[134,58,63];col[z[3]]=[211,189,156];col[(z[0]==len(names))&z[2]]=[166,63,69];selected.append((p.stem,col))
 def image(z):
  col=np.full(z[2].shape+(3,),[14,23,37],np.uint8);col[z[2]]=[134,58,63];col[z[3]]=[211,189,156];col[(z[0]==len(names))&z[2]]=[166,63,69];return col
 modes=[('stock',image(stock)),('historical',image(hist))]+selected;h=145;w=220;im=Image.new('RGB',(w*3,h*((len(modes)+2)//3)), 'white');dr=ImageDraw.Draw(im)
 for i,(n,z)in enumerate(modes):
  xx=i%3*w;yy=i//3*h;im.paste(Image.fromarray(z).resize((210,120)),(xx,yy+20));dr.text((xx+2,yy+2),n,fill='black')
 im.save(OUT/f'cpu-alternatives-{a}.jpg',quality=90)
(OUT/'cpu-alternatives0330.json').write_text(json.dumps({'scope':__doc__,'roi':roi,'rows':rows,'releaseReady':False},indent=2))
