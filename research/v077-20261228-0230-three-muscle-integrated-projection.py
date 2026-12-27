"""Private local diagnostic: exact geometry of all 17 atlas muscles, with
native trapezius, corrected middle deltoid and minor rhomboid simultaneously
substituted. Pixel-center CPU depth projection at the actual matched WebKit
camera. Actual stock color masks identify the previous visible tip regions,
but the projection does not render all bones, other soft tissue, or actual
shading. Not actual simultaneous browser rendering and not medical evidence."""
from pathlib import Path as P
import numpy as np,json,hashlib
from PIL import Image
W=P('recovery1228-0230/work');D=P('recovery1227-2130/work/actual-stock');T=W/'wide-stock';A=W/'prior-visual';I=W/'integrated-input';J=lambda p:json.load(open(p));H=lambda b:hashlib.sha256(b).hexdigest()
r=J(T/'receipt.json');sources={x['id']:x for x in r['source']};vis=J(A/'receipt.json');manifest=J(I/'manifest.json');assert vis['complete']and not vis['errors'];names=list(sources);ti=names.index('v59TrapUpper');mi=names.index('v60DeltMid');ri=names.index('v58RhomboidMinor')
x0,y0,x1,y1=320,340,475,425
def read(p,sha,typ):
 b=p.read_bytes();assert H(b)==sha;return np.frombuffer(b,typ).reshape(-1,3)
out=[]
for row in manifest['rows']:
 e=row['angle'];s=next(x for x in r['poses']if x['angle']==e);v=next(x for x in vis['frames']if x['angle']==e and x['yaw']==225);img=np.array(Image.open(A/v['stock']['png']).convert('RGB')).astype(np.int16);assert H((A/v['stock']['png']).read_bytes())==v['stock']['pngSHA'];source=next(x for x in vis['sources']if x['angle']==e);assert source['hashes']==row['source']
 M=np.array(v['stock']['pv']).reshape(4,4).T
 def project(q):
  q=q.copy().astype(float);q[:,0]=-28*.00555-q[:,0];v=np.c_[q,np.ones(len(q))]@M.T;u=v[:,:3]/v[:,3,None];return np.c_[(u[:,0]+1)*img.shape[1]/2,(1-u[:,1])*img.shape[0]/2,u[:,2]]
 def raster(q,F):
  t=project(q)[F];lo=t[:,:,:2].min(1);hi=t[:,:,:2].max(1);ix=np.flatnonzero((hi[:,0]>=x0+.5)&(lo[:,0]<=x1-.5)&(hi[:,1]>=y0+.5)&(lo[:,1]<=y1-.5));out=np.full((y1-y0,x1-x0),np.inf)
  for j in ix:
   v=t[j];xl=max(x0,int(np.ceil(lo[j,0]-.5)));xh=min(x1-1,int(np.floor(hi[j,0]-.5)));yl=max(y0,int(np.ceil(lo[j,1]-.5)));yh=min(y1-1,int(np.floor(hi[j,1]-.5)))
   if xl>xh or yl>yh:continue
   a=v[1,:2]-v[0,:2];b=v[2,:2]-v[0,:2];det=a[0]*b[1]-a[1]*b[0]
   if abs(det)<1e-12:continue
   xx,yy=np.meshgrid(np.arange(xl,xh+1)+.5-v[0,0],np.arange(yl,yh+1)+.5-v[0,1]);u=(xx*b[1]-yy*b[0])/det;w=(a[0]*yy-a[1]*xx)/det;z=np.where((u>=-1e-8)&(w>=-1e-8)&(u+w<=1+1e-8),v[0,2]*(1-u-w)+v[1,2]*u+v[2,2]*w,np.inf);out[yl-y0:yh-y0+1,xl-x0:xh-x0+1]=np.minimum(out[yl-y0:yh-y0+1,xl-x0:xh-x0+1],z)
  return out
 ds=[]
 for id in names:
  f=s['files'][id];q=read(T/f['name'],f['sha'],'<f4');f0=sources[id]['files']['faces'];F=read(D/f0['name'],f0['sha'],'<u4');ds.append(raster(q,F))
 baseDepth=np.stack(ds);base=np.argmin(baseDepth,axis=0);base[np.isinf(np.min(baseDepth,axis=0))]=-1
 actual=img[y0:y1,x0:x1];red=(actual[:,:,0]>65)&(actual[:,:,0]-actual[:,:,2]>25)&(actual[:,:,0]-actual[:,:,1]>20);blue=(actual[:,:,2]>65)&(actual[:,:,2]-actual[:,:,0]>30)&(actual[:,:,2]-actual[:,:,1]>20)
 xx,yy=np.meshgrid(np.arange(x0,x1),np.arange(y0,y1));rt=(xx>=344)&(xx<=390)&(yy>=365)&(yy<=407)&red&(base==ti);bt=(xx>=429)&(xx<=445)&(yy>=368)&(yy<=385)&blue&(base==mi)
 candidateDepth=baseDepth.copy()
 for m in row['muscles']:
  f=m['files']['candidate'];q=read(I/f['name'],f['sha'],'<f4');f=m['files']['candidateFaces'];F=read(I/f['name'],f['sha'],'<u4');candidateDepth[names.index(m['id'])]=raster(q,F)
 new=np.argmin(candidateDepth,axis=0);new[np.isinf(np.min(candidateDepth,axis=0))]=-1
 o=dict(angle=e,actualStockImageSHA=v['stock']['pngSHA'],stockRedMarked=int(rt.sum()),retainedRedTrap=int((rt&(new==ti)).sum()),stockBlueMarked=int(bt.sum()),retainedBlueMid=int((bt&(new==mi)).sum()),newTrapFront=int(((base!=ti)&(new==ti)).sum()),newMidFront=int(((base!=mi)&(new==mi)).sum()),newRhomboidFront=int(((base!=ri)&(new==ri)).sum()))
 out.append(o);print(o,flush=True)
(W/'integrated-projection-0230.json').write_text(json.dumps(dict(scope=__doc__,region=[x0,y0,x1,y1],sourceChartSHA=manifest['nativeSHA'],rows=out,releaseReady=False),indent=2))
