from pathlib import Path
from PIL import Image,ImageDraw
import numpy as np,json,gzip,hashlib
D=Path('work0830');R=D/'raw-ci';P=Path('/tmp/raw-render0830');O=D/'results';H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(R/'receipt.json'));m=json.load(open(P/'manifest0830.json'));assert r['complete'] and not r['errors'] and not r['releaseReady'] and len(r['rows'])==7
prior=json.load(gzip.open('work0330/repo/research/20261231-0800/gh-composite-receipt0800.json.gz'));assert r['rows'][0]['capture']['sha']==prior['rows'][2]['capture']['sha']
ims=[]
for i,f in enumerate(r['rows']):
 a=np.array(Image.open(R/f'raw-{i}.png').convert('RGBA'));assert a.shape==(620,740,4) and H(a[::-1].tobytes())==f['capture']['sha'];assert f['capture']['err']==0 and len(f['visible'])==17
 for q in f['draws']:
  u=next(x for x in m['rows']if x['kind']==q['kind'] and x['angle']==q['angle']and f['mode']in x['modes']);assert q['faces']==3*u['faces']
 ims.append(a)
for i in [1,2,3,4,6]:
 for k in ('camera','bones','fullPose','visible'):assert r['rows'][i][k]==r['rows'][1][k]
for a,b in [(0,5),(2,6)]:assert np.array_equal(ims[a],ims[b])
assert len(r['uploads'])==len(m['rows'])==9
for u in r['uploads']:
 q=next(x for x in m['rows']if x['kind']==u['kind']and x['angle']==u['angle']and x['modes']==u['modes']);assert u['indexExact'] and u['positionSHA']==q['positionSHA']==H((P/q['file']).read_bytes()) and u['indexSHA']==q['facesSHA']==H((P/q['facesFile']).read_bytes()) and u['vertices']==q['vertices']and u['faces']==q['faces']
def fg(im):
 bg=im[30,700,:3].astype(int);return np.any(np.abs(im[:,:,:3].astype(int)-bg)>4,axis=2)
def beige(im):
 R,G,B=np.moveaxis(im[:,:,:3].astype(float),-1,0);return (R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
rows=[]
for i in (1,2,3,4):
 j=0 if i==1 else 1;f=r['rows'][i];x=ims[j];y=ims[i];mask=fg(x);my=fg(y);be=beige(x);by=beige(y);roi=np.s_[100:300,290:520];xs=np.arange(290,520);p=np.where(mask[roi],xs[None,:],-1).max(1);q=np.where(my[roi],xs[None,:],-1).max(1);sel=(p>=0)&(q>=0);d=p[sel]-q[sel]
 row={'mode':f['mode'],'rigMode':f['rigMode'],'baselineIndex':j,'changedPixels':int(np.any(x!=y,2).sum()),'foregroundAdded':int((my&~mask).sum()),'foregroundRemoved':int((mask&~my).sum()),'beigeROI':int(by[roi].sum()),'baselineBeigeROI':int(be[roi].sum()),'beigeAdded':int((by&~be)[roi].sum()),'beigeRemoved':int((be&~by)[roi].sum()),'rightShrinkMaxPx':int(d.max(initial=0)),'rightGrowMaxPx':int(-d.min(initial=0)),'rowsShrinkOver2':int((d>2).sum()),'rowsGrowOver2':int((d<-2).sum()),'jsMs':f['capture']['js'],'finishMs':f['capture']['finish']};rows.append(row);print(row)
(O/'actual-raw-proof0830.json').write_text(json.dumps({'scope':'Actual ordinary WebKit raw source mesh substitutions, 17 identical visible source muscles, same camera/pose, exact source and uploaded mesh buffers, fallback/repeat exact. Not real device or clinical.', 'rawFrames':len(ims),'uploads':r['uploads'],'priorStockHashExact':True,'fallbackRepeatExact':True,'rows':rows,'releaseReady':False},indent=2));(O/'actual-raw-receipt0830.json.gz').write_bytes(gzip.compress((R/'receipt.json').read_bytes(),mtime=0))
mont=Image.new('RGB',(420*3,370*2),'white');dr=ImageDraw.Draw(mont)
for i in range(5):
 f=r['rows'][i];im=Image.fromarray(ims[i]).convert('RGB').crop((110,40,540,410));im.thumbnail((420,345));x=i%3*420;y=i//3*370;mont.paste(im,(x+(420-im.width)//2,y+22));dr.text((x+4,y+4),f"{f['rigMode']} / {f['mode']}",fill='black')
mont.save(O/'actual-raw-montage0830.jpg',quality=90)
