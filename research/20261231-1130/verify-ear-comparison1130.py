"""Paired actual WebKit same-checkout source-equivalent render audit.
Raw receipts and independent normals must already have been verified for
each original/retriangulated layout. No FPS, device or release claim."""
from pathlib import Path
import sys,json,hashlib,numpy as np
from PIL import Image,ImageDraw
B=Path(sys.argv[1]);E=Path(sys.argv[2]);out=Path(sys.argv[3]);sameRun="--cross-run" not in sys.argv[4:]
base=json.load(open(B/'receipt.json'));ear=json.load(open(E/'receipt.json'))
for p in [B,E]:assert json.load(open(p/'actual-proof.json'))['rawFramesVerified']==14
assert base['complete'] and ear['complete'] and not(base['errors'] or ear['errors'])
def entries(r):
 o={}
 for j,x in enumerate(r['frames']):o[f'sequence-{j}.png']=x
 for x in r['altFrames']:o[f'{x["angle"]}-{x["view"]}-{x["mode"]}.png']=x
 for x in r['returns']:o['return-'+x['mode']+'.png']=x
 for k,key in [('guard.png','a'),('stockguard.png','b')]:o[k]={'mode':'guard','r':r['guards'][0][key]}
 return o
A,C=entries(base),entries(ear);assert A.keys()==C.keys()
rows=[];ims={}
for filename,a in A.items():
 b=C[filename];assert a['mode']==b['mode']
 for key in ['camera','fullPose','bones','visible']:assert a['r'][key]==b['r'][key],(filename,key)
 p,q=a['r']['capture'],b['r']['capture']
 x=np.array(Image.open(B/filename).convert('RGBA'));y=np.array(Image.open(E/filename).convert('RGBA'))
 assert x.shape==y.shape and p['w']==q['w'] and p['h']==q['h']
 d=np.abs(x[:,:,:3].astype(np.int16)-y[:,:,:3].astype(np.int16));mx=d.max(2)
 control=a['mode']in ['stock','guard']
 if control:assert p['sha']==q['sha'] and not mx.any(),filename
 row={'frame':filename,'mode':a['mode'],'control':control,'pixels':int(mx.size),'changedPixels':int((mx>0).sum()),'maxChannelDifference':int(mx.max()),'pixelsOver8':int((mx>8).sum()),'pixelsOver32':int((mx>32).sum()),'meanAbsRGB':float(d.mean()),'baseRGBA':p['sha'],'earRGBA':q['sha'],'baseCaptureFinishMs':p['finish'],'earCaptureFinishMs':q['finish'],'baseCaptureJsMs':p['js'],'earCaptureJsMs':q['js']}
 if not control:
  row.update(baseNormalMs=a['normalMs'],earNormalMs=b['normalMs'],baseUpload=a['upload'],earUpload=b['upload'],baseNormalSHA=a['normalSHA'],earNormalSHA=b['normalSHA'],baseIndexSHA=a['indexSHA'],earIndexSHA=b['indexSHA'])
  assert a['indexSHA']!=b['indexSHA']
 rows.append(row);ims[filename]=(x,y,mx)
metrics={}
for key in ['CaptureFinishMs','CaptureJsMs','NormalMs']:
 r=[x for x in rows if not x['control']];p=np.array([x['base'+key]for x in r]);q=np.array([x['ear'+key]for x in r]);metrics[key]={'originalMedian':float(np.median(p)),'earMedian':float(np.median(q)),'medianPerFrameDelta':float(np.median(q-p)),'pairs':len(p)}
control=[x for x in rows if x['control']];metrics['stockControlCaptureFinishMs']={'baseMedian':float(np.median([x['baseCaptureFinishMs']for x in control])),'earMedian':float(np.median([x['earCaptureFinishMs']for x in control]))}
out.mkdir(exist_ok=True,parents=True)
r={'scope':__doc__,'rows':rows,'metrics':metrics,'sameRunnerComparison':sameRun,'timingAssessment':'Same runner sequential samples only, not FPS' if sameRun else 'Independent runs; timing measurements are descriptive and no comparative speed claim','rawMatchedFrames':len(rows),'controlExact':True,'releaseReady':False}
(out/'ear-paired-proof1130.json').write_text(json.dumps(r,indent=2))
labels=['90-oblique-fixed.png','90-oblique-slide.png','90-default315-fixed.png','90-default315-slide.png']
M=Image.new('RGB',(3*370,4*330),'white');dr=ImageDraw.Draw(M)
for i,n in enumerate(labels):
 x,y,d=ims[n];heat=np.zeros_like(x[:,:,:3]);heat[:,:,0]=np.minimum(d.astype(np.int16)*3,255)
 for j,(im,label)in enumerate([(x,'original'),(y,'ear'),(heat,'difference ×3')]):
  t=Image.fromarray(im).convert('RGB');t.thumbnail((370,310));M.paste(t,(j*370,i*330+20));dr.text((j*370+5,i*330+4),n[:-4]+' '+label,fill='black')
M.save(out/'ear-paired-montage1130.jpg',quality=92)
print('metrics',metrics,'pixels',[(x['frame'],x['changedPixels'],x['maxChannelDifference'],x['pixelsOver8'],x['pixelsOver32'],round(x['meanAbsRGB'],3))for x in rows])
