"""Independent single-mode actual WebKit receipt and visual comparison.
Previous candidate and isolated common-map runs are different runner executions:
no performance comparison, physical-device or release claim. Verify
9 raw frames, exact source split/draw/normal/rig, returns and guard.
"""
from pathlib import Path
import sys,json,hashlib,gzip,numpy as np
from PIL import Image,ImageDraw
E,B,P=map(Path,sys.argv[1:4]);mode=sys.argv[4];assert mode in ['fixed','slide'];H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(E/'receipt.json'));b=json.load(open(B/'receipt.json'));p=json.load(open(P/'receipt.json'));n=json.load(open(E/'single-normal-proof.json'))
assert r['complete']and not r['errors']and not r['releaseReady'] and len(r['frames'])==2 and len(r['altFrames'])==4 and len(r['returns'])==1 and len(r['guards'])==1
assert n['mode']==mode and r['dynamic']['rows']==1
rig={x['angle']:x['meta']['bones']for x in json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))['poses']}
def raw(D,filename,x):
 im=np.asarray(Image.open(D/filename).convert('RGBA'));c=x['capture'];assert im.shape==(c['h'],c['w'],4)and H(im[::-1].tobytes())==c['sha']and c['err']==0;return im
def actual(x):
 assert x['mode']==mode and x['angle']==90 and x['normalSHA']==n['sha']and x['split']
 for k,v in [('highSHA','hi'),('lowSHA','lo'),('decodedSHA','decoded'),('indexSHA','faces')]:assert H((P/f'{mode}-{v}.bin').read_bytes())==x[k]==p['facesSHA'if k=='indexSHA'else k]
 y=x['r'];assert y['guard']and y['guardInfo']['boneMatch']and y['guardInfo']['boneMaxDiff']==0 and y['bones']==rig[90] and len(y['visible'])==17 and y['draws']==[{'kind':'lat','mode':'dynamic','indexCount':p['childFaces']*3}] and y['capture']['pose']==90 and not y['capture']['auto']and not y['capture']['software']and not y['capture']['webgl2']
def equalContext(x,y,control=False):
 for k in ['camera','fullPose','bones','visible']:assert x[k]==y[k],k
 if control:assert x['capture']['sha']==y['capture']['sha']
rows=[];views={}
def compare(name,basefile,earfile,bx,ex,control=False):
 bs,es=bx['r'],ex['r'];equalContext(bs,es,control);a=raw(B,basefile,bs);q=raw(E,earfile,es)
 delta=np.abs(a[:,:,:3].astype(np.int16)-q[:,:,:3].astype(np.int16));mx=delta.max(2)
 o={'view':name,'control':control,'baseRGBA':bs['capture']['sha'],'commonRGBA':es['capture']['sha'],'changedPixels':int((mx>0).sum()),'pixelsOver8':int((mx>8).sum()),'pixelsOver32':int((mx>32).sum()),'maxChannelDiff':int(mx.max()),'meanAbsRGB':float(delta.mean()),'baseCaptureMs':bs['capture']['finish'],'commonCaptureMs':es['capture']['finish']}
 if not control:o.update(baseNormalMs=bx['normalMs'],commonNormalMs=ex['normalMs'])
 rows.append(o);return a,q,mx
for i,x in enumerate(r['frames']):
 actual(x);j=next(k for k,y in enumerate(b['frames'])if y['mode']==mode)
 o=compare('lateral',f'sequence-{j+i}.png',f'sequence-{i}.png',b['frames'][j+i],x);views['lateral']=o
assert r['frames'][0]['r']['capture']['sha']==r['frames'][1]['r']['capture']['sha']
for x in r['altFrames']:
 ctrl=x['mode']=='stock';name=x['view'];old=next(y for y in b['altFrames']if y['mode']==x['mode']and y['view']==name)
 if not ctrl:actual(x)
 filename=f'90-{name}-{x["mode"]}.png';o=compare(name,filename,filename,old,x,ctrl)
 if not ctrl:views[name]=o
x=r['returns'][0];actual(x);y=next(y for y in b['returns']if y['mode']==mode);compare('return','return-'+mode+'.png','return-'+mode+'.png',y,x);assert x['r']['capture']['sha']==r['frames'][0]['r']['capture']['sha']
for k,name in [('a','guard.png'),('b','stockguard.png')]:
 a=raw(E,name,r['guards'][0][k]);q=raw(B,name,b['guards'][0][k]);assert np.array_equal(a,q)
assert r['guards'][0]['a']['capture']['pose']==60 and not r['guards'][0]['a']['guard']and not r['guards'][0]['a']['draws']and r['guards'][0]['a']['capture']['sha']==r['guards'][0]['b']['capture']['sha']
M=Image.new('RGB',(3*370,3*330),'white');d=ImageDraw.Draw(M)
for i,k in enumerate(['lateral','oblique','default315']):
 a,q,mx=views[k];heat=np.zeros_like(a[:,:,:3]);heat[:,:,0]=np.minimum(mx.astype(np.int16)*3,255)
 for j,(x,lab)in enumerate([(a,'previous'),(q,'common'),(heat,'difference ×3')]):
  img=Image.fromarray(x).convert('RGB');img.thumbnail((370,310));M.paste(img,(370*j,330*i+20));d.text((370*j+3,330*i+3),mode+' '+k+' '+lab,fill='black')
M.save(E/'isolated-common-montage1200.jpg',quality=93)
q={'scope':__doc__,'mode':mode,'rawFramesVerified':9,'fixedOrSlideRepeatAndReturnExact':True,'stockGuardExact':True,'sameRunnerTiming':False,'rows':rows,'releaseReady':False}
(E/'isolated-common-proof1200.json').write_text(json.dumps(q,indent=2));print(rows)
