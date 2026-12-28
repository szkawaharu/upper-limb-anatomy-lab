"""Independent visual readback of already-completed actual 90-degree WebKit run.
No geometry alteration, only measured projected pixels and matched screenshots."""
import hashlib,json,base64,sys
from pathlib import Path
from PIL import Image,ImageDraw
import numpy as np
A=Path('test-results/v077-deltoid90-source'); O=Path('test-results/v077-deltoid90-review-0030');O.mkdir(parents=True,exist_ok=True)
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
r=json.loads((A/'receipt.json').read_text());assert r['complete'] and not r['errors'] and len(r['frames'])==9
expect={'mid':('b2e2ee723c093876fb2f2f35a8efedb39dcc14c21821108dc9ced14c5de3046b','d012cef762836fc2b55bdc1bd0ea07a3c76d717493a4bb966f1be9adf3f92536'),'post':('f0ead7233729670775faf13455091fb5d1fc279c7553750e85c05508f8c9bef1','a606f1815c6cdbb7acdcc9a7d8be8db98fa946bba810ce07271a407ab7cb6f15')}
assert len(r['deltoidUploads'])==2
for x in r['deltoidUploads']:
 assert (x['positionSHA'],x['faceSHA'])==expect[x['kind']] and x['indexExact']
views=['posterior-close','oblique315','front'];out={'scope':__doc__,'ci':52328445643,'artifact':18063813075,'receiptSHA':H(A/'receipt.json'),'uploads':r['deltoidUploads'],'rows':[],'releaseReady':False}
def load(p): return np.asarray(Image.open(p).convert('RGBA'))
def metrics(z):
 a=z[:,:,:3].astype(float);rr,gg,bb=a[:,:,0],a[:,:,1],a[:,:,2]
 masks={'mid':(gg>rr*1.45)&(gg>bb*1.45)&(gg>65),
 'post':(rr>gg*1.45)&(bb>gg*1.45)&(rr>65)&(bb>65)&(np.abs(rr-bb)<np.maximum(rr,bb)*.55),
 'trap':(rr>bb*1.45)&(gg>bb*1.35)&(rr>65)&(gg>65),
 'ant':(gg>rr*1.45)&(bb>rr*1.45)&(gg>65)&(bb>65)}
 out={'w':int(z.shape[1]),'h':int(z.shape[0])}
 for k,m in masks.items():
  y=np.flatnonzero(m.sum(1)>=10);lo=np.array([np.flatnonzero(m[yy])[0] for yy in y],dtype=int);hi=np.array([np.flatnonzero(m[yy])[-1]for yy in y],dtype=int)
  l=int(len(y)*.1);h=int(np.ceil(len(y)*.9));yy=y[l:h];aa=lo[l:h];bb=hi[l:h];steps=np.maximum(np.abs(np.diff(aa)),np.abs(np.diff(bb)))[np.diff(yy)==1];steps.sort()
  out[k]={'pixels':int(m.sum()),'rows':len(y),'range':[int(lo.min()),int(hi.max()),int(y[0]),int(y[-1])]if len(y)else None,'maxAdjacent':int(steps[-1])if len(steps)else None,'p95Adjacent':int(steps[int(.95*(len(steps)-1))])if len(steps)else None}
 return out
W,Ht=300,252;header=24;canvas=Image.new('RGB',(4*W,3*(Ht+header)),(26,30,36));draw=ImageDraw.Draw(canvas)
for i,view in enumerate(views):
 rows=[x for x in r['frames']if x['view']==view];assert len(rows)==3
 a,b,c=rows
 for row in rows:
  assert row['a']['exactBoneMatch'] and len(row['a']['visible'])==17 and not row['a']['native']['applicable']
  assert row['a']['camera']==a['a']['camera'] and row['a']['fullPose']==a['a']['fullPose'] and row['a']['bones']==a['a']['bones']
  assert row['a']['capture']['err']==0
  assert sorted(x['kind']for x in row['a']['deltoidDraw'])==(['mid','post']if row['label']=='repaired'else [])
 x=load(A/f'{view}-stock-ordinary.png');y=load(A/f'{view}-repaired-ordinary.png');z=load(A/f'{view}-stock-return-ordinary.png');assert np.array_equal(x,z)
 t=load(A/f'{view}-stock-highlight.png');u=load(A/f'{view}-repaired-highlight.png')
 m=metrics(t);n=metrics(u)
 assert m==a['b']['colorMetrics'] and n==b['b']['colorMetrics'],(view,m,a['b']['colorMetrics'])
 diff=np.any(x!=y,axis=2);d={'view':view,'pixelCount':int(diff.size),'ordinaryChanged':int(diff.sum()),'stockReturnChanged':int(np.any(x!=z,axis=2).sum()),'stockColor':m,'repairedColor':n,'files':{p.name:H(p)for p in A.glob(f'{view}-*.png')}}
 out['rows'].append(d)
 for j,(tag,img)in enumerate([('stock',x),('mid + post',y),('stock tint',t),('mid + post tint',u)]):
  im=Image.fromarray(img).convert('RGB');im.thumbnail((W,Ht),Image.Resampling.LANCZOS);xx=j*W;yy=i*(Ht+header);draw.text((xx+5,yy+4),view+' '+tag,fill='white');canvas.paste(im,(xx+(W-im.width)//2,yy+header))
out['allMatched']=all(x['stockReturnChanged']==0 for x in out['rows'])
(O/'independent.json').write_text(json.dumps(out,indent=2));canvas.save(O/'review.jpg',quality=80)
print('ACTUAL90_REVIEW '+json.dumps(out,separators=(',',':')),flush=True)
b64=base64.b64encode((O/'review.jpg').read_bytes()).decode()
print('REVIEW_SHA '+H(O/'review.jpg'),flush=True)
for i in range(0,len(b64),12000):print('REVIEW_B64 '+str(i//12000)+' '+b64[i:i+12000],flush=True)
