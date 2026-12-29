import json,hashlib,numpy as np
from pathlib import Path
from PIL import Image,ImageDraw
p=Path('recover0330/four90-original');H=lambda b:hashlib.sha256(b).hexdigest()
R=json.loads((p/'receipt.json').read_text());src=json.load(open('/tmp/four90-0330/four90.json'));assert R['complete'] and not R['errors'] and not R['releaseReady'] and R['runtime']['backend']=='WebGL 1.0'
for u in R['runtime']['uploads']:
 r=next(x for x in src['rows'] if x['kind']==u['kind']);assert u['position']==r['vSHA'] and u['index']==r['fSHA'] and u['vertices']==r['vertices'] and u['faces']==r['faces'] and u['indexExact']
views=['oblique315','right-lateral','right-oblique'];modes={ 'stock':[],'trap':['trap'],'pair':['mid','post'],'three':['trap','mid','post'],'lat':['lat'],'four':['trap','mid','post','lat']}
out={'ci':52586910839,'artifact':18173091656,'archiveSHA':'3d688c3af54c43c2ff352ad8eec770d08a00df94110da9799116dfbd952ebae3','receiptSHA':H((p/'receipt.json').read_bytes()),'uploads':R['runtime']['uploads'],'frames':[],'guards':[],'visualComparisons':[],'releaseReady':False}
def verify(file,r):
 z=(p/(file+'.png')).read_bytes();a=np.array(Image.open(p/(file+'.png')).convert('RGBA'));assert H(a[::-1].tobytes())==r['capture']['sha'];assert not r['capture']['software'] and not r['capture']['webgl2'] and r['capture']['err']==0
 return a,{'pngSHA':H(z),'rawRGBA':r['capture']['sha'],'ms':r['capture']['finish'],'jsMs':r['capture']['js']}
A={}
def colors(a):
 r,g,b=np.moveaxis(a[:,:,:3].astype(float),-1,0)
 return dict(mid=(g>1.45*r)&(g>1.45*b)&(g>65),post=(r>1.45*g)&(b>1.45*g)&(r>65)&(b>65)&(abs(r-b)<.55*np.maximum(r,b)),trap=(r>1.45*b)&(g>1.35*b)&(r>65)&(g>65),lat=(b>1.6*r)&(b>1.35*g)&(b>65))
for v in views:
 rows=[x for x in R['frames'] if x['view']==v];first=next(x['r']for x in rows if x['label']=='stock-ordinary')
 for x in rows:
  l=x['label'];r=x['r'];a,m=verify(v+'-'+l,r);A[v,l]=a
  mode=l.split('-')[0] if l!='return' else 'stock'
  assert sorted(set(d['kind']for d in r['draws']))==sorted(modes[mode])
  assert r['fullPose']==first['fullPose'] and r['bones']==first['bones']==src['rig'] and r['camera']==first['camera'] and len(r['visible'])==17 and r['match']
  out['frames'].append(dict(view=v,label=l,**m))
 assert np.array_equal(A[v,'stock-ordinary'],A[v,'return'])
 s=A[v,'stock-ordinary'];t=A[v,'three-ordinary'];l=A[v,'lat-ordinary'];f=A[v,'four-ordinary']
 c0=colors(A[v,'stock-identify']);c1=colors(A[v,'four-identify'])
 out['visualComparisons'].append(dict(view=v,stockToFour=int(np.any(s!=f,axis=-1).sum()),stockToThree=int(np.any(s!=t,axis=-1).sum()),stockToLat=int(np.any(s!=l,axis=-1).sum()),threeToFour=int(np.any(t!=f,axis=-1).sum()),returnExact=True,coarseTintPixels={k:[int(c0[k].sum()),int(c1[k].sum())]for k in c0}))
for g in R['guards']:
 prefix=f"guard-{g['angle']}-{g['plane']}";a,m=verify(prefix+'-stock',g['s']);b,n=verify(prefix+'-four',g['r']);assert np.array_equal(a,b) and not g['r']['match'] and not g['r']['draws'];out['guards'].append({'angle':g['angle'],'plane':g['plane'],'exact':True,'stock':m,'four':n})
assert len(out['frames'])==31 and len(out['guards'])==2
w,h=370,310;labs=['stock-ordinary','three-ordinary','four-ordinary','stock-identify','four-identify'];im=Image.new('RGB',(w*len(labs),(h+25)*len(views)),(25,25,25));d=ImageDraw.Draw(im)
for j,v in enumerate(views):
 for i,l in enumerate(labs):
  im.paste(Image.fromarray(A[v,l]).convert('RGB').resize((w,h)),(i*w,j*(h+25)+25));d.text((i*w+5,j*(h+25)+5),v+' '+l,fill='white')
im.save('recover0330/four90-montage.jpg',quality=93)
Path('recover0330/four90-visual-proof0330.json').write_text(json.dumps(out,indent=2));print(json.dumps(out['visualComparisons'],indent=2));print('35 real captures verified; 3 exact returns, 2 exact fallback pairs')
