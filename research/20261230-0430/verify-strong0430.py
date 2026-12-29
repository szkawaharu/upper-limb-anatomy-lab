from pathlib import Path
import json,hashlib,numpy as np
from PIL import Image,ImageDraw
H=lambda x:hashlib.sha256(x).hexdigest();p=Path('recover0430/four90-strong');repo=Path('recover0430/repo/research/20261230-0400')
r=json.loads((p/'receipt.json').read_text());cfg=json.loads((repo/'four90-strong-input0400.json').read_text());assert r['complete'] and not r['errors'] and not r['releaseReady'] and r['runtime']['backend']=='WebGL 1.0'
for u in r['runtime']['uploads']:
 m=next(x for x in cfg['rows']if x['kind']==u['kind']);assert u['position']==m['vSHA'] and u['index']==m['fSHA'] and u['vertices']==m['vertices'] and u['faces']==m['faces'] and u['indexExact']
assert len(r['runtime']['uploads'])==8
views=['oblique315','right-lateral','right-oblique'];modes={'stock':[],'guarded':['trapG','midG','postG','lat'],'target':['trapS','midG','postG','lat']}
out={'scope':'Independent original WebGL1 raw image and exact position, index, bones, pose guard verification. Static 90-degree research, no continuous/medical/physical-device release claim.','artifact':18177950206,'artifactSHA':'eb2ca0878a71dff9b1ae603e342095a30bf7a08249cb0d6907c3c09cf61d8611','receiptSHA':H((p/'receipt.json').read_bytes()),'runtime':r['runtime'],'frames':[],'guards':[],'visualComparisons':[],'releaseReady':False}
def verify(file,x):
 b=(p/(file+'.png')).read_bytes();a=np.array(Image.open(p/(file+'.png')).convert('RGBA'));assert H(a[::-1].tobytes())==x['capture']['sha'];assert x['capture']['err']==0 and not x['capture']['webgl2'] and not x['capture']['software']
 return a,{'pngSHA':H(b),'rgbaSHA':x['capture']['sha'],'finishMs':x['capture']['finish'],'jsMs':x['capture']['js']}
A={}
def beige(a):
 R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return (R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
q=np.load(repo.parent/'20261230-0330/shoulder-provenance0330.npz');pix=q['pixel'];ray=json.loads((repo/'source-ray0400.json').read_text())['rows'];src52=np.array([x['bone']=='clavicle' and x.get('neutralFirstCrossMm',1e5)<=20 for x in ray]);src73=np.array([x['bone']=='clavicle' and x['neutralRayCrossings']>0 for x in ray]);assert src52.sum()==52 and src73.sum()==73
for v in views:
 rr=[x for x in r['frames']if x['view']==v];first=next(x['r']for x in rr if x['label']=='guarded-ordinary')
 for f in rr:
  l=f['label'];x=f['r'];a,b=verify(v+'-'+l,x);A[v,l]=a;k=l.split('-')[0]if l!='return'else'guarded'
  assert sorted(set(z['kind']for z in x['draws']))==sorted(modes[k]);assert x['bones']==first['bones']==cfg['rig'] and x['camera']==first['camera'] and x['fullPose']==first['fullPose'] and x['match'] and len(x['visible'])==17
  out['frames'].append(dict(view=v,label=l,**b))
 assert np.array_equal(A[v,'guarded-ordinary'],A[v,'return']);s=A[v,'guarded-ordinary'];t=A[v,'target-ordinary'];z={'view':v,'changedOrdinaryPixels':int(np.any(s!=t,axis=-1).sum()),'returnExact':True}
 if v=='oblique315':
  z['roi']={}
  for k in ['guarded','target']:
   a=A[v,k+'-ordinary'];m=beige(a)[155:235,320:450];v0=m[pix[:,0],pix[:,1]];z['roi'][k]={'coarseBeigeCount':int(m.sum()),'source52Beige':int(v0[src52].sum()),'source73Beige':int(v0[src73].sum()),'all906Beige':int(v0.sum())}
 out['visualComparisons'].append(z)
for g in r['guards']:
 prefix=f"guard-{g['angle']}-{g['plane']}";a,m=verify(prefix+'-stock',g['s']);b,n=verify(prefix+'-four',g['r']);assert np.array_equal(a,b) and not g['r']['match'] and not g['r']['draws'];out['guards'].append({'angle':g['angle'],'plane':g['plane'],'exact':True,'stock':m,'target':n})
assert len(out['frames'])==15 and len(out['guards'])==2
labs=['guarded-ordinary','target-ordinary','guarded-identify','target-identify'];w,h=370,310;im=Image.new('RGB',(w*len(labs),(h+25)*len(views)),(20,20,20));d=ImageDraw.Draw(im)
for i,v in enumerate(views):
 for j,l in enumerate(labs):im.paste(Image.fromarray(A[v,l]).convert('RGB').resize((w,h)),(j*w,i*(h+25)+25));d.text((j*w+5,i*(h+25)+5),v+' '+l,fill='white')
im.save('recover0430/stage/research/20261230-0430/four90-strong-montage.jpg',quality=93)
Path('recover0430/stage/research/20261230-0430/four90-strong-proof0430.json').write_text(json.dumps(out,indent=2));print(json.dumps(out['visualComparisons'],indent=2));print('19 actual images independently verified')
