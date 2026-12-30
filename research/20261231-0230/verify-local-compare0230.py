from PIL import Image,ImageDraw
import numpy as np,json,hashlib,gzip
from pathlib import Path
D=Path('work0230trap');R=D/'local-compare';r=json.load(open(R/'receipt.json'));a=json.load(open(D/'ablation/receipt.json'));m=json.load(open(D/'local-render-payload/trap-compare-manifest.json'))
H=lambda b:hashlib.sha256(b).hexdigest()
assert r['complete'] and not r['errors'] and not r['releaseReady'] and len(r['frames'])==12
im=[]
for i,f in enumerate(r['frames']):
 p=np.array(Image.open(R/f'trap-compare-{i}.png').convert('RGBA'));im.append(p)
 assert p.shape==(620,740,4) and H(p[::-1].tobytes())==f['capture']['sha'] and f['capture']['err']==0 and len(f['visible'])==17
 assert bool(f['draws'])==(i in (1,3,5,7,8))
 if f['draws']:assert f['guard'] and all(x['angle']==f['angle'] and x['kind']=='v59TrapUpper' and x['faces']==m['faces']*3 for x in f['draws'])
for p,q in [(0,1),(2,3),(4,5),(6,7),(0,9),(1,8),(10,11)]:
 for k in ['camera','fullPose','bones','visible']:assert r['frames'][p][k]==r['frames'][q][k]
for p,q in [(0,9),(1,8),(10,11)]:assert np.array_equal(im[p],im[q])
assert r['frames'][0]['capture']['sha']==a['frames'][0]['capture']['sha'] and r['frames'][4]['capture']['sha']==a['frames'][8]['capture']['sha']
assert all(u['positionSHA']==next(x['positionSHA']for x in m['rows']if x['angle']==u['angle']) and u['indexSHA']==m['facesSHA'] and u['indexExact'] for u in r['uploads'])
rows=[]
for i,j in [(0,1),(2,3),(4,5),(6,7)]:
 x,y=im[i],im[j];bg=x[30,700,:3].astype(int);fg=lambda z:np.any(np.abs(z[:,:,:3].astype(int)-bg)>4,axis=2)
 roi=(335,157,403,203);x0,y0,x1,y1=roi
 rem=fg(x)&~fg(y);add=fg(y)&~fg(x)
 row={'angle':r['frames'][i]['angle'],'yaw':r['frames'][i]['yaw'],'changedPixels':int(np.any(x!=y,axis=2).sum()),'lostForeground':int(rem.sum()),'addedForeground':int(add.sum()),'roiLost':int(rem[y0:y1,x0:x1].sum()),'roiAdded':int(add[y0:y1,x0:x1].sum())}
 if i in [0,4]:
  h=np.array(Image.open(D/'ablation'/f'ablation-{1 if i==0 else 9}.png').convert('RGBA'))
  flap=fg(x)&~fg(h);s=np.s_[y0:y1,x0:x1];row['ablationRoiLost']=int(flap[s].sum());row['localRemovedAblationRoi']=int((rem&flap)[s].sum())
 rows.append(row)
out={'scope':'Actual 12 WebKit RGBA frames independent pixel hashes; no clinical or device approval.', 'rows':rows,'stockAbationIdentity':True,'returnFallbackExact':True,'all17Visible':True,'pairBoneCameraExact':True,'uploads':r['uploads'],'releaseReady':False}
(D/'local-compare-proof0230.json').write_text(json.dumps(out,indent=2));(D/'local-compare-receipt0230.json.gz').write_bytes(gzip.compress((R/'receipt.json').read_bytes(),mtime=0));print(json.dumps(rows))
