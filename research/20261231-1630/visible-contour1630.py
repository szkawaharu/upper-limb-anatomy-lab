"""Read-only shoulder contour provenance at actual 105-degree matched
WebKit captures: exact source-parent triangulation, CPU layer/depth and
actual RGB comparison. Attribution only; not a clinical segmentation."""
from pathlib import Path
s=Path('research/20261231-1530/middle-cpu-sweep1530.py').read_text().split("roi=(315,135,495,265);a=105")[0]
exec(compile(s,'contour-source','exec'))
from scipy.ndimage import binary_erosion,label
D=Path('../grid1400');A=Path('../grid1600/render'); rr=json.load(open(A/'receipt.json')); rr0=rr; assert rr['complete'];roi=(315,135,495,265);r0=next(x for x in rr['frames']if x['angle']==105 and x['yaw']==315 and x['mode']=='stock');c=r0['camera'];rg=r0['bones'];pose=next(x for x in sr['poses']if x['angle']==105);assert rg==pose['meta']['bones'];names=[];layers=[];P={}
for k,(vx,ff)in bone.items():
 v=trans(vx,rg[k])*S;names.append(k);layers.append(raster(v,ff,roi,c));P[k]=(v,ff)
for rec in sr['source']:
 k=rec['id'];v=rd(R,pose['files'][k],'<f4');f=rd(R/'reference',rec['files']['faces'],'<u4');names.append(k);layers.append(raster(v,f,roi,c));P[k]=(v,f)
def part(t,stem):
 p=D/(t+'-part');q=json.load(open(p/'receipt.json'));assert q['ownerFloat32Exact']and q['edgeViolations']==q['areaViolations']==0
 v=np.fromfile(p/(stem+'-decoded.bin'),'<f8').reshape(-1,3);f=np.fromfile(p/(stem+'-faces.bin'),'<u4').reshape(-1,3);pa=np.fromfile(p/(stem+'-parents.bin'),'<u4');sx=np.fromfile(p/(stem+'-source-mm.bin'),'<f8').reshape(-1,3);assert H(v.tobytes())==q['decodedSHA']and H(f.tobytes())==q['facesSHA'];return v,f,pa,sx
ui=names.index('v59TrapUpper');mi=names.index('v59TrapMiddle')
u=part('trap-intermediate-105-1500-rayfit1530','trap');m=part('middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600','middle')
known={ui:u,mi:m}; U=layers.copy();U[ui]=raster(u[0],u[1],roi,c);U[mi]=raster(m[0],m[1],roi,c)
# Stock and rendered near2 actual captures share exact camera and rig.
colors=np.array([[209,196,164],[223,210,174],[247,221,134]]+[[110,55,75]]*17,np.uint8)
palette=[[231,103,90],[128,109,213],[125,204,190],[219,147,220],[120,156,221],[171,100,85],[224,87,149],[120,174,100],[203,110,48],[104,220,125],[124,158,84],[155,128,215],[220,180,110],[112,180,190],[170,150,110],[180,125,180],[160,160,160]]
colors[3:]=palette
labels=[]
M=Image.new('RGB',(1080,320),'white');draw=ImageDraw.Draw(M)
for i,(ls,idx) in enumerate([(layers,0),(U,2)]):
 Z=np.stack([q[1]for q in ls]);ids=Z.argmax(0);valid=np.isfinite(Z.max(0));Fpix=np.full(ids.shape+(3,),[14,23,37],np.uint8);Fpix[valid]=colors[ids[valid]];raw=np.array(Image.open(A/f'trap-compare-{idx}.png').convert('RGBA'));assert H(raw[::-1].tobytes())==rr['frames'][idx]['capture']['sha']
 if i==0:
  M.paste(Image.fromarray(raw[roi[1]:roi[3],roi[0]:roi[2],:3]).resize((360,260)),(0,30));draw.text((4,8),'Stock actual (315 yaw)',fill='black')
 else:
  M.paste(Image.fromarray(raw[roi[1]:roi[3],roi[0]:roi[2],:3]).resize((360,260)),(360,30));M.paste(Image.fromarray(Fpix).resize((360,260),Image.Resampling.NEAREST),(720,30));draw.text((364,8),'Near2 actual',fill='black');draw.text((724,8),'CPU source layer labels',fill='black')
  for y in range(145,265,20):
   yy=30+2*(y-roi[1]);draw.line((360,yy,1080,yy),fill=(255,255,255),width=1);draw.text((724,yy+1),str(y),fill='black',stroke_width=1,stroke_fill='white')
  for x in range(325,495,20):
   xx=2*(x-roi[0]);draw.line((720+xx,30,720+xx,290),fill=(255,255,255),width=1);draw.text((720+xx+1,276),str(x),fill='black',stroke_width=1,stroke_fill='white')
  for k in np.unique(ids[valid]):
   if int((ids[valid]==k).sum())<10:continue
   co=colors[k].tolist();labels.append(dict(id=names[k],color=co,pixels=int(((ids==k)&valid).sum())))
M.save(Path('../grid1600')/'visible-contour1630.jpg',quality=96)
out=dict(scope='Same-body 105-degree CPU contour attribution on matched actual captures; nonclinical.',roi=roi,layerLegend=labels,snapshotSHA=rr['frames'][2]['capture']['sha'],releaseReady=False);Path('../grid1600/visible-contour1630.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
# retain raw CPU layer arrays and provenance for targeted next pass
np.savez_compressed('../grid1600/visible-contour1630.npz',names=np.array(names),**{f'depth_{i}':q[1]for i,q in enumerate(U)},**{f'face_{i}':q[0]for i,q in enumerate(U)},**{f'bary_{i}':q[2]for i,q in enumerate(U)})
