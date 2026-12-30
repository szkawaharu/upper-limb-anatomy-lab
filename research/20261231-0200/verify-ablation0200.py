from pathlib import Path
import json,hashlib,zipfile,gzip,sys
import numpy as np
from PIL import Image,ImageDraw
D=Path('work0200rig');P=D/'flap-ablation0200.zip';H=lambda b:hashlib.sha256(b).hexdigest();A=D/'ablation';A.mkdir(exist_ok=True)
assert H(P.read_bytes())==sys.argv[1]
with zipfile.ZipFile(P)as z:assert z.testzip()is None and all(Path(n).name==n for n in z.namelist());z.extractall(A);raw=z.read('receipt.json')
r=json.loads(raw);assert r['complete']and not r['errors']and len(r['frames'])==11
images=[];rows=[]
for i,x in enumerate(r['frames']):
 c=x['capture'];im=np.asarray(Image.open(A/f'ablation-{i}.png').convert('RGBA'));assert im.shape==(c['h'],c['w'],4)and H(im[::-1].tobytes())==c['sha']and c['err']==0 and x['fullPose']['elev']==x['angle']and x['fullPose']['plane']==90 and len(x['visible'])==17-len(x['hidden']) and not set(x['visible'])&set(x['hidden'])
 images.append(im);rows.append({'index':i,'angle':x['angle'],'hidden':x['hidden'],'rgbaSHA':c['sha'],'camera':x['camera'],'boneSHA':H(json.dumps(x['bones'],sort_keys=True).encode())})
assert np.array_equal(images[0],images[7])
# Fixed pre-specified crop from the visible jagged superior shoulder margin
# in the independent baseline stock screenshots (740x620).
roi=(335,157,403,203);xmin,ymin,xmax,ymax=roi
for i,row in enumerate(rows):
 k=0 if row['angle']==30 else 8;assert row['camera']==rows[k]['camera']and row['boneSHA']==rows[k]['boneSHA']
 a=images[k][ymin:ymax,xmin:xmax,:3].astype(int);b=images[i][ymin:ymax,xmin:xmax,:3].astype(int);bg=images[k][30,700,:3].astype(int)
 fg=lambda z:np.any(np.abs(z-bg)>4,axis=2)
 row['roiBaselineForeground']=int(fg(a).sum());row['roiHiddenForeground']=int(fg(b).sum());row['roiForegroundRemoved']=int((fg(a)&~fg(b)).sum());row['roiForegroundAdded']=int((~fg(a)&fg(b)).sum());row['roiChangedPixels']=int(np.any(a!=b,axis=2).sum())
# Compare exact stock baselines from broad diagnostic when camera is identical.
for i in [0,8]:
 p=Path('work0200rig/extracted')/f'stock-{rows[i]["angle"]:g}-315.png';old=np.asarray(Image.open(p).convert('RGBA'));rows[i]['earlierStockExactPixels']=bool(np.array_equal(old,images[i]))
M=Image.new('RGB',(4*370,3*330),'white');draw=ImageDraw.Draw(M)
for j,(x,i)in enumerate(zip(rows,images)):
 t=Image.fromarray(i).convert('RGB');t.thumbnail((370,310));cx=(j%4)*370;cy=(j//4)*330;M.paste(t,(cx,cy+20));draw.text((cx+5,cy+3),f'{x["angle"]} deg / hide {",".join(x["hidden"]) or "none"}',fill='black')
M.save(D/'flap-ablation0200-montage.jpg',quality=88)
C=Image.new('RGB',(4*272,3*220),'white');draw=ImageDraw.Draw(C)
for j,(x,i)in enumerate(zip(rows,images)):
 t=Image.fromarray(i).convert('RGB').crop(roi).resize((272,184));cx=(j%4)*272;cy=(j//4)*220;C.paste(t,(cx,cy+22));draw.text((cx+5,cy+3),f'{x["angle"]} / {",".join(x["hidden"]) or "all"} / -{x["roiForegroundRemoved"]}',fill='black')
C.save(D/'flap-ablation0200-crop.jpg',quality=94)
q={'scope':'Same-body stock muscle visibility ablation only at actual WebKit poses, pixel ROI diagnostic not proof of anatomical cause, not a fix or physical-device test.','run':52800483146,'artifact':int(sys.argv[2]),'zipSHA':sys.argv[1],'rawFramesVerified':11,'baselineReturnExact':True,'roiXYXY':roi,'rows':rows,'releaseReady':False};(D/'flap-ablation0200-proof.json').write_text(json.dumps(q,indent=2));(D/'flap-ablation0200-receipt.json.gz').write_bytes(gzip.compress(raw,mtime=0));print([(x['angle'],x['hidden'],x['roiForegroundRemoved'],x['roiForegroundAdded'])for x in rows])
