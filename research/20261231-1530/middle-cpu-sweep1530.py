"""Independent CPU front-layer diagnostic of 105 trapezius candidates
on the same actual measured rig/camera. Not actual WebKit rendering,
anatomical segmentation, or acceptance. Flat color diagnostic only."""
from pathlib import Path
s=Path('research/20261231-0330/shoulder-source0330.py').read_text().split('roi=(320,155,450,235)')[0]
s=s.replace("D=Path('work0330');R=Path('/tmp/stock-trap0330');A=D/'payload';OUT=D/'results';IMG=Path('work0300/actual-coupled')","D=Path('../grid1400');R=Path('/tmp/stock-component1000');A=D/'trap';OUT=Path('../grid1500/intermediate-actual');IMG=OUT")
s=s.replace("json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1])","json.load(open('research/20261231-0330/atlas-receipt0330.json'))")
exec(compile(s,'cpu-layer-source','exec'))
roi=(315,135,495,265);a=105;f=next(x for x in rr['frames']if x['angle']==a and x['yaw']==315 and x['mode']=='stock');c=f['camera'];rg=f['bones'];pose=next(x for x in sr['poses']if x['angle']==a);assert rg==pose['meta']['bones']
layers=[];names=[]
for k,(vx,ff) in bone.items():names.append(k);layers.append(raster(trans(vx,rg[k])*S,ff,roi,c)[1])
for p in sr['source']:
 k=p['id'];names.append(k);layers.append(raster(rd(R,pose['files'][k],'<f4'),rd(R/'reference',p['files']['faces'],'<u4'),roi,c)[1])
stock=np.stack(layers);ui=names.index('v59TrapUpper');mi=names.index('v59TrapMiddle')
def decoded(tag,k):
 p=D/(tag+'-part');q=json.load(open(p/'receipt.json'));assert q['ownerFloat32Exact']and q['edgeViolations']==q['areaViolations']==0
 v=np.fromfile(p/(k+'-decoded.bin'),'<f8').reshape(-1,3);f=np.fromfile(p/(k+'-faces.bin'),'<u4').reshape(-1,3);assert H(v.tobytes())==q['decodedSHA']and H(f.tobytes())==q['facesSHA']
 return raster(v,f,roi,c)[1]
upper=decoded('trap-intermediate-105-1500','trap')
base=stock.copy();base[ui]=upper
beige_actual=beige(np.array(Image.open(IMG/'trap-compare-5.png').convert('RGBA'))[roi[1]:roi[3],roi[0]:roi[2]])
rows=[];mont=Image.new('RGB',(3*360,2*290),'white');dr=ImageDraw.Draw(mont)
colors=np.array([[204,191,161]]*3+[[134,50,54]]*17)
colors[ui]=[222,90,100];colors[mi]=[155,69,183]
stock_b=(stock.argmax(0)<3)&np.isfinite(stock.max(0))
base_b=(base.argmax(0)<3)&np.isfinite(base.max(0))
all_cases=[('stock',stock),('upper-only',base)]
for mode in ['0','0.25','1','3']:
 q=base.copy();q[mi]=decoded('middle-separate-a105-h16-1530-ray'+mode,'middle');all_cases.append(('middle-ray'+mode,q))
for i,(mode,d) in enumerate(all_cases):
 k=d.argmax(0);valid=np.isfinite(d.max(0));B=(k<3)&valid;row={'mode':mode,'bonePixels':int(B.sum()),'newVsUpper':int((B&~base_b).sum()),'removedVsUpper':int((base_b&~B).sum()),'newVsStock':int((B&~stock_b).sum()),'removedVsStock':int((stock_b&~B).sum()),'actualUpperBeigeOverlap':int((B&beige_actual).sum()),'upperFrontPixels':int(((k==ui)&valid).sum()),'middleFrontPixels':int(((k==mi)&valid).sum())};rows.append(row)
 I=np.full((k.shape[0],k.shape[1],3),[14,23,37],np.uint8);I[valid]=colors[k[valid]];im=Image.fromarray(I).resize((360,260));x=(i%3)*360;y=(i//3)*290;mont.paste(im,(x,y+28));dr.text((x+5,y+5),f'{mode} bone={row["bonePixels"]}',fill='black')
mont.save(OUT/'middle-cpu-sweep1530.jpg',quality=95);(OUT/'middle-cpu-sweep1530.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2));print(rows,flush=True)
