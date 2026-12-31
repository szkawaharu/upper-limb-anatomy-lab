"""Actual close-up local image-gradient diagnosis of exactly matched
residual versus crease-adjusted renderer frames. Project the prior
visible source-parent seam edges, compare a common red-muscle pixel
neighborhood and a control ring. Image gradients are shading/texture
clues, not proof of anatomy, topology, or real-device appearance."""
from pathlib import Path
import json,gzip,numpy as np,hashlib
from PIL import Image,ImageDraw
from scipy.ndimage import sobel
D=Path('../grid2330');A=D/'combined-actual';P=D/'combined-payload';H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'));r=json.load(open(A/'receipt.json'));assert r['complete']
w=json.load(gzip.open('research/20261231-2300/residual-visible-crease-witnesses2300.json.gz'));w=[x for x in w if x['tag']=='direct-residual-post2300' and x['muscle']=='v60DeltMid' and x['dihedralDeg']>45]
def pos(mode):
 q=next(q for q in m['rows']if q['kind']=='v60DeltMid'and q['mode']==mode);a=(P/q['hi']).read_bytes();b=(P/q['lo']).read_bytes();assert H(a)==q['highSHA']and H(b)==q['lowSHA'];Z=np.frombuffer(a,'<f4').astype('<f8')+np.frombuffer(b,'<f4');assert H(Z.tobytes())==q['decodedSHA'];return Z.reshape(-1,3)
p0=pos('creaseBase');p1=pos('candidate')
def project(V,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V-np.asarray(c['target']);return np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom']]
def grad(a):
 gray=a[:,:,:3].astype(float)@np.array([.2126,.7152,.0722]);gx=sobel(gray,axis=1)/8;gy=sobel(gray,axis=0)/8;return np.hypot(gx,gy)
def red(a):
 r,g,b=a[:,:,:3].astype(float).transpose(2,0,1);return(r>25)&(r>g*1.3)&(r>b*1.2)
rows=[];M=Image.new('RGB',(4*370,2*340),'white');dr=ImageDraw.Draw(M)
for vi,yaw in enumerate([45,0]):
 i=11+vi*2;a,b=r['frames'][i:i+2];assert(a['angle'],a['yaw'],a['mode'])==(135,yaw,'creaseBase')and(b['angle'],b['yaw'],b['mode'])==(135,yaw,'candidate')and a['camera']==b['camera'];c=a['camera'];ims=[]
 for j,f in enumerate([a,b]):
  im=np.array(Image.open(A/f'trap-compare-{i+j}.png').convert('RGBA'));assert H(im[::-1].tobytes())==f['capture']['sha'];ims.append(im)
 h0,w0=ims[0].shape[:2];mask=Image.new('1',(w0,h0),0);outer=Image.new('1',(w0,h0),0);md=ImageDraw.Draw(mask);od=ImageDraw.Draw(outer);selected=[q for q in w if yaw in q['views']]
 for q in selected:
  for V in [p0,p1]:
   pp=project(V[q['edge']],c);md.line([tuple(x)for x in pp],fill=1,width=9);od.line([tuple(x)for x in pp],fill=1,width=25)
 mm=np.asarray(mask);oo=np.asarray(outer);redBoth=red(ims[0])&red(ims[1]);core=mm&redBoth;ring=oo&~mm&redBoth;g=[grad(x)for x in ims];delta=np.max(np.abs(ims[1][:,:,:3].astype(float)-ims[0][:,:,:3]),2)
 def stats(sel):
  return dict(pixels=int(sel.sum()),changed=int((delta[sel]>0).sum()),meanGradient=[float(np.mean(x[sel]))for x in g],p90Gradient=[float(np.quantile(x[sel],.9))for x in g],meanAbsRGBDelta=float(np.mean(delta[sel])))
 q=dict(view=yaw,selectedEdges=len(selected),seamCore=stats(core),controlRing=stats(ring));rows.append(q);print(q,flush=True)
 for j,im in enumerate(ims):
  pic=Image.fromarray(im).convert('RGB');annot=pic.copy();d=ImageDraw.Draw(annot)
  for e in selected:
   v=project([p0,p1][j][e['edge']],c);d.line([tuple(x)for x in v],fill=(255,230,50),width=2)
  pic.thumbnail((360,312));annot.thumbnail((360,312));M.paste(pic,((2*j)*370,vi*340+22));M.paste(annot,((2*j+1)*370,vi*340+22))
  for t in range(2):dr.text(((2*j+t)*370+4,vi*340+4),f'{yaw} {["residual","combined"][j]} {"overlay"if t else "actual"}',fill='black')
M.save(D/'actual-close-gradient-montage2330.jpg',quality=94);(D/'actual-close-gradient2330.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
