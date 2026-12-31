"""Actual matched baseline/candidate WebKit image-gradient and bone-proxy
diagnosis near source-relative visible seam edges. Red masks and projected
edges are image clues, not a proof of anatomical surface continuity."""
import sys,json,gzip,hashlib,numpy as np
from pathlib import Path
from PIL import Image,ImageDraw
from scipy.ndimage import sobel
A,P,tag=Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3]
R=Path('research/20261231-2330');H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(P/'manifest.json'));r=json.load(open(A/'receipt.json'));assert r['complete'] and len(r['frames'])==15 and not r['errors']
expected=json.load(open(R/(tag+'-parts.json')))
old=json.load(open('research/20261231-2300/direct-combined-crease2300-parts.json'))
for q in m['rows']:
 if q['kind'] in ['v60DeltMid','v60DeltPost']:
  d=next(x for x in (expected if q['mode']=='candidate' else old)['rows'] if x['id']==q['kind'])
  assert all(q[k]==d[k] for k in ['highSHA','lowSHA','facesSHA','decodedSHA'])
w=json.load(gzip.open(R/'close-seam-witnesses2330.json.gz'))
w=[x for x in w if x['tag']=='direct-combined-crease2300' and x['excessDeg']>30 and x['viewBits']&48]
def pos(k,mode):
 q=next(q for q in m['rows']if q['kind']==k and q['mode']==mode);a=(P/q['hi']).read_bytes();b=(P/q['lo']).read_bytes();assert H(a)==q['highSHA']and H(b)==q['lowSHA'];Z=np.frombuffer(a,'<f4').astype('<f8')+np.frombuffer(b,'<f4');assert H(Z.tobytes())==q['decodedSHA'];return Z.reshape(-1,3)
def project(V,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V-np.asarray(c['target']);return np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom']]
def grad(a):
 gray=a[:,:,:3].astype(float)@np.array([.2126,.7152,.0722]);return np.hypot(sobel(gray,axis=1)/8,sobel(gray,axis=0)/8)
def red(a):
 r,g,b=a[:,:,:3].astype(float).transpose(2,0,1);return(r>25)&(r>g*1.3)&(r>b*1.2)
ks=['v60DeltMid','v60DeltPost'];C=[(pos(k,'joint' if k==ks[0] else 'guard'),pos(k,'candidate')) for k in ks]
rows=[];M=Image.new('RGB',(4*370,2*340),'white');dr=ImageDraw.Draw(M)
for vi,yaw in enumerate([45,0]):
 i=11+vi*2;a,b=r['frames'][i:i+2];assert(a['angle'],a['yaw'],a['mode'])==(135,yaw,'joint') and (b['angle'],b['yaw'],b['mode'])==(135,yaw,'candidate') and a['camera']==b['camera'];c=a['camera'];ims=[]
 for j,f in enumerate([a,b]):
  im=np.array(Image.open(A/f'trap-compare-{i+j}.png').convert('RGBA'));assert H(im[::-1].tobytes())==f['capture']['sha'];ims.append(im)
 h0,w0=ims[0].shape[:2];redBoth=red(ims[0])&red(ims[1]);g=[grad(x)for x in ims];delta=np.max(np.abs(ims[1][:,:,:3].astype(float)-ims[0][:,:,:3]),2)
 selected=[]
 for k,v in zip(ks,C):
  ww=[q for q in w if q['muscle']==k and f'{yaw}close' in q['views']];selected.append(ww)
  mask=Image.new('1',(w0,h0),0);outer=Image.new('1',(w0,h0),0);md=ImageDraw.Draw(mask);od=ImageDraw.Draw(outer)
  for q in ww:
   for V in v:
    pp=project(V[q['edge']],c);md.line([tuple(x)for x in pp],fill=1,width=9);od.line([tuple(x)for x in pp],fill=1,width=25)
  mm=np.asarray(mask);oo=np.asarray(outer);core=mm&redBoth;ring=oo&~mm&redBoth
  def stats(sel):
   return dict(pixels=int(sel.sum()),changed=int((delta[sel]>0).sum()),meanGradient=[float(np.mean(x[sel]))for x in g],p90Gradient=[float(np.quantile(x[sel],.9))for x in g],meanAbsRGBDelta=float(np.mean(delta[sel]))) if sel.any() else dict(pixels=0)
  rows.append(dict(view=yaw,muscle=k,selectedEdges=len(ww),seamCore=stats(core),controlRing=stats(ring)))
 for j,im in enumerate(ims):
  pic=Image.fromarray(im).convert('RGB');annot=pic.copy();d=ImageDraw.Draw(annot)
  for ii,(ww,v) in enumerate(zip(selected,C)):
   for e in ww:
    pp=project(v[j][e['edge']],c);d.line([tuple(x)for x in pp],fill=[(255,230,50),(60,220,255)][ii],width=2)
  pic.thumbnail((360,312));annot.thumbnail((360,312));M.paste(pic,((2*j)*370,vi*340+22));M.paste(annot,((2*j+1)*370,vi*340+22))
  for t in range(2):dr.text(((2*j+t)*370+4,vi*340+4),f'{yaw} {["combined",tag][j]} {"overlay"if t else "actual"}',fill='black')
M.save(A/'candidate-close-gradient-montage2330.jpg',quality=94)
(A/'candidate-close-gradient2330.json').write_text(json.dumps(dict(scope=__doc__,candidate=tag,rows=rows,releaseReady=False),indent=2));print(json.dumps(rows))
