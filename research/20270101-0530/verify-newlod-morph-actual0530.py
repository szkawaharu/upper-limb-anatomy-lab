"""Exact actual archive verification of new protected 50k LOD GPU morph.
Compare native WebKit CPU/GPU and old 48k GPU frame in identical scene.
Only a display diagnostic. No complete continuous contact, physical device
or clinical/release assertion."""
from pathlib import Path
import io,json,hashlib,zipfile,statistics,sys,numpy as np
from PIL import Image,ImageDraw
H=lambda b:hashlib.sha256(b).hexdigest()
actual,payload,old=map(zipfile.ZipFile,sys.argv[1:4]);O=Path(sys.argv[4]);O.mkdir(exist_ok=True,parents=True)
for z in (actual,payload,old):assert z.testzip() is None and len(z.namelist())==len(set(z.namelist()))
r=json.loads(actual.read('receipt.json'));r0=json.loads(old.read('receipt.json'));m=json.loads(payload.read('manifest.json'))
assert m==json.load(open('research/20270101-0530/lower-newlod-morph-payload-manifest0530.json')) and m['faces']==156276 and m['vertices']==78172
assert r['complete']and not r['errors']and not r['releaseReady']and json.loads(actual.read('watchdog.json'))['state']=='renderer-exited-zero'
refs=[m['indices']]+[e[k]for e in m['endpoints']for k in ('high','low')]+[c for q in m['intervals']for c in q['coefficients']];assert len(refs)==28
for d in refs:
 b=payload.read(d['file']);assert H(b)==d['sha256']and len(b)==4*int(np.prod(d['shape']))
for e in m['endpoints']:
 h=np.frombuffer(payload.read(e['high']['file']),dtype='<f4').astype('<f8');l=np.frombuffer(payload.read(e['low']['file']),dtype='<f4').astype('<f8');assert H((h+l).tobytes())==e['decodedSHA']
assert r['uploads']['actualStaticBufferHashes']==r['uploads']['expectedStaticBufferHashes']==[d['sha256']for d in refs]
seq=[(90,'stock')]+[(a,mode)for a in (15,45,75,105,120,135,150,171)for mode in ('cpu','gpu')]+[(90,'stock')]
def img(z,x):
 a=np.asarray(Image.open(io.BytesIO(z.read(x['name']+'.png'))).convert('RGBA'));assert H(a[::-1].tobytes())==x['capture']['sha'];return a
def difference(A,B):
 d=np.abs(A[:,:,:3].astype('i2')-B[:,:,:3].astype('i2'));q=d.max(2);return dict(pixels=int(q.size),changed=int((q>0).sum()),gt1=int((q>1).sum()),gt8=int((q>8).sum()),gt32=int((q>32).sum()),mae=float(d.mean()),max=int(d.max()))
assert len(r['frames'])==len(seq)==len(r0['frames'])==18
imgs=[];oldimgs=[];keys=['camera','bones','fullPose','visible']
for i,(x,y,(a,mode))in enumerate(zip(r['frames'],r0['frames'],seq)):
 assert x['angle']==y['angle']==a and x['mode']==y['mode']==mode and x['fullPose']['plane']==90 and len(x['visible'])==17
 assert all(x[k]==y[k]for k in keys) and x['guard']==(mode!='stock') and not x['capture']['software']and not x['capture']['webgl2']and x['capture']['err']==0
 if mode!='stock':assert x['draws']and all(d['faces']==m['faces']and d['elev']==a and d['mode']==mode for d in x['draws'])
 if mode=='gpu':assert x['stats']['uploads']==x['stats']['cpuUpdates']==x['stats']['bytes']==0 and x['stats']['gpuDraws']>0
 imgs.append(img(actual,x));oldimgs.append(img(old,y))
assert np.array_equal(imgs[0],imgs[-1])and np.array_equal(imgs[0],oldimgs[0])
rows=[]
for i in range(1,17,2):
 x,y=r['frames'][i:i+2];assert all(x[k]==y[k]for k in keys);rows.append(dict(angle=x['angle'],newCpuGpu=difference(imgs[i],imgs[i+1]),oldVsNewGpu=difference(oldimgs[i+1],imgs[i+1])))
angles=[0,30,60,90,105,135,150,171,150,135,105,90,60,30,0];motion={}
for q,mode in zip(r['motion'],('cpu','gpu')):
 assert q['mode']==mode and len(q['rows'])==len(angles)and all(x['requested']==x['actual']==a and x['guard']for x,a in zip(q['rows'],angles))
 assert all(d['faces']==m['faces']and d['mode']==mode for d in q['draws'])and all(any(d['elev']==a for d in q['draws'])for a in angles)
 s=q['stats'];assert mode!='gpu' or (s['uploads']==s['bytes']==s['cpuUpdates']==0 and s['gpuDraws']>0)
 motion[mode]=dict(stats=s,medianSubmitMs=statistics.median(x['submitMs']for x in q['rows']),medianFinishMs=statistics.median(x['finishMs']for x in q['rows']))
assert all(a['bones']==b['bones']for a,b in zip(r['motion'][0]['rows'],r['motion'][1]['rows']))
out=Image.new('RGB',(720,4*290),'white');dr=ImageDraw.Draw(out)
for row,i in enumerate([2,6,12,16]):
 for col,a in enumerate([oldimgs[i],imgs[i]]):
  im=Image.fromarray(a[:,:,:3]);im.thumbnail((360,262));x=col*360;y=row*290;out.paste(im,(x,y+20));dr.text((x+5,y+3),f"{r['frames'][i]['angle']} "+('old48k'if col==0 else 'new50k'),fill='black')
out.save(O/'verified-newlod-morph-montage.jpg',quality=90)
q=dict(scope=__doc__,staticBuffers=28,frames=18,pairedScenes=8,stockExactReturn=True,matchedOldScenes=18,rows=rows,motion=motion,releaseReady=False)
(O/'verified-newlod-morph-proof.json').write_text(json.dumps(q,indent=2));print(json.dumps(q))
