from pathlib import Path
import numpy as np,json,hashlib,sys
from PIL import Image,ImageDraw
H=lambda x:hashlib.sha256(x).hexdigest()
mode=sys.argv[1] if len(sys.argv)>1 else 'guarded'
p=Path('recover0400/four90-'+mode);R=json.loads((p/'receipt.json').read_text());cfg=json.load(open('/tmp/four90-0400/four90.json' if mode=='guarded' else '/tmp/four90-divfree0400/four90.json'))
assert R['complete'] and not R['errors'] and not R['releaseReady'] and R['runtime']['backend']=='WebGL 1.0';assert len(R['runtime']['uploads'])==8
for u in R['runtime']['uploads']:
 q=next(x for x in cfg['rows']if x['kind']==u['kind']);assert u['position']==q['vSHA'] and u['index']==q['fSHA'] and u['vertices']==q['vertices'] and u['faces']==q['faces'] and u['indexExact']
views=['oblique315','right-lateral','right-oblique'];modes={'stock':[],'four':['trap','mid','post','lat'],'guarded':['trapG','midG','postG','lat'],'target':['trapT'if mode=='guarded'else 'trapD','midG','postG','lat']}
out={'scope':'Independent raw image and original source/position/index/pose verification, static 90°, no full motion or physical-device claim.','receiptSHA':H((p/'receipt.json').read_bytes()),'runtime':R['runtime'],'frames':[],'guards':[],'visualComparisons':[],'releaseReady':False}
def verify(file,r):
 b=(p/(file+'.png')).read_bytes();a=np.array(Image.open(p/(file+'.png')).convert('RGBA'));assert H(a[::-1].tobytes())==r['capture']['sha'];assert r['capture']['err']==0 and not r['capture']['webgl2'] and not r['capture']['software'];return a,{'pngSHA':H(b),'rgbaSHA':r['capture']['sha'],'ms':r['capture']['finish']}
A={}
def beige(a):
 rr,g,b=np.moveaxis(a[:,:,:3].astype(float),-1,0);return (rr>=g)&(g>=b)&(g>70)&(g>rr*.70)&(b>g*.60)
q=np.load('recover0400/repo/research/20261230-0330/shoulder-provenance0330.npz');pix=q['pixel'];ray=json.load(open('/tmp/shoulder0400/source-ray0400.json'))['rows'];src52=np.array([r['bone']=='clavicle' and r.get('neutralFirstCrossMm',1e5)<=20 for r in ray]);src73=np.array([r['bone']=='clavicle' and r['neutralRayCrossings']>0 for r in ray]);assert src52.sum()==52 and src73.sum()==73
firstMode='stock'if mode=='guarded'else'guarded'
for v in views:
 rows=[x for x in R['frames']if x['view']==v];first=next(x['r']for x in rows if x['label']==firstMode+'-ordinary')
 for x in rows:
  lab=x['label'];r=x['r'];a,b=verify(v+'-'+lab,r);A[v,lab]=a;k=lab.split('-')[0]if lab!='return'else firstMode
  assert sorted(set(d['kind']for d in r['draws']))==sorted(modes[k]);assert r['bones']==first['bones']==cfg['rig'] and r['camera']==first['camera'] and r['fullPose']==first['fullPose'] and r['match'] and len(r['visible'])==17
  out['frames'].append(dict(view=v,label=lab,**b))
 assert np.array_equal(A[v,firstMode+'-ordinary'],A[v,'return']);s=A[v,'guarded-ordinary'];t=A[v,'target-ordinary']
 p0=Path('recover0330/four90-original')/(v+'-four-ordinary.png');old=np.asarray(Image.open(p0).convert('RGBA'))
 row={'view':v,'priorFourChangedPixels':int(np.any(old!=s,axis=-1).sum()),'targetVsGuardedChangedPixels':int(np.any(s!=t,axis=-1).sum()),'returnExact':True}
 if mode=='guarded':row['priorFourExactAcrossCI']=bool(np.array_equal(old,A[v,'four-ordinary']))
 if v=='oblique315':
  row['roi']={}
  for k in ([firstMode,'four','guarded','target']if mode=='guarded'else ['guarded','target']):
   a=A[v,k+'-ordinary'];m=beige(a)[155:235,320:450];v0=m[pix[:,0],pix[:,1]];row['roi'][k]={'coarseBeigeCount':int(m.sum()),'source52Beige':int(v0[src52].sum()),'source73Beige':int(v0[src73].sum()),'all906Beige':int(v0.sum())}
 out['visualComparisons'].append(row)
for g in R['guards']:
 prefix=f"guard-{g['angle']}-{g['plane']}";a,m=verify(prefix+'-stock',g['s']);b,n=verify(prefix+'-four',g['r']);assert np.array_equal(a,b) and not g['r']['match'] and not g['r']['draws'];out['guards'].append({'angle':g['angle'],'plane':g['plane'],'exact':True,'stock':m,'target':n})
assert len(out['frames'])==(27 if mode=='guarded'else 15) and len(out['guards'])==2
labs=['stock-ordinary','four-ordinary','guarded-ordinary','target-ordinary','target-identify']if mode=='guarded'else ['guarded-ordinary','target-ordinary','guarded-identify','target-identify']
w,h=370,310;img=Image.new('RGB',(w*len(labs),(h+25)*len(views)),(25,25,25));draw=ImageDraw.Draw(img)
for j,v in enumerate(views):
 for i,l in enumerate(labs):img.paste(Image.fromarray(A[v,l]).convert('RGB').resize((w,h)),(w*i,(h+25)*j+25));draw.text((w*i+5,(h+25)*j+5),v+' '+l,fill='white')
img.save(f'recover0400/four90-{mode}-montage.jpg',quality=92)
Path(f'recover0400/four90-{mode}-proof0400.json').write_text(json.dumps(out,indent=2));print(json.dumps(out['visualComparisons'],indent=2));print(len(out['frames'])+4,'actual images verified')
