"""Actual native-ID visible upper-trapezius boundary witness at measured135.
Match candidate pixels to same exact split payload front triangle/barycentric
projection. Manual image inspection motivates the new visible pointed edge,
but masks are diagnostics (not anatomy or coverage requirements)."""
from pathlib import Path
import numpy as np,json,hashlib,ctypes as ct,subprocess,sys
from scipy.ndimage import label,binary_erosion,binary_dilation,distance_transform_edt
from PIL import Image,ImageDraw
C=Path('../grid0930');P=C/'d3';D=Path('research/20270101-0930');H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(P/'manifest.json'));assert m==json.load(open('research/20270101-0630/middle-crease-d3-payload-manifest0630.json'));r=next(x for x in m['rows']if x['kind']=='v59TrapUpper')
def f(k,h,t):
 b=(P/r[k]).read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,3)
V=f('hi','highSHA','<f4').astype(float)+f('lo','lowSHA','<f4');F=f('f','facesSHA','<u4');assert H(V.tobytes())==r['decodedSHA']
so=C/'fast-raster.so';subprocess.run(['g++','-std=c++17','-O3','-shared','-fPIC','-o',str(so),'research/20261231-1730/fast-raster1730.cpp'],check=True);lib=ct.CDLL(str(so));fptr=lib.raster;p=ct.c_void_p;fptr.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fptr.restype=None
def proj(V,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V-np.array(c['target']);return np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z]
def fast(c):
 v=np.ascontiguousarray(proj(V,c),'<f8');f=np.ascontiguousarray(F,'<u4');d=np.empty((c['h'],c['w']),'<f8');i=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fptr(v.ctypes.data,f.ctypes.data,len(f),0,0,c['w'],c['h'],d.ctypes.data,i.ctypes.data,b.ctypes.data);return i,d,b
rows=[];samples=[];lostBorder=[]
for group in ['A','B']:
 folder=C/group;rep=json.load(open(folder/'receipt.json'));assert rep['complete'];legend=rep['legend'];col=np.array(legend['muscle:right:v59TrapUpper'])
 for yaw in sorted({f['yaw']for f in rep['frames']}):
  im={}
  for mode in ['stock','upper135','upper-middle135']:
   f0=next(x for x in rep['frames']if x['yaw']==yaw and x['mode']==mode and x['pass']=='identifier');c=f0['camera'];assert f0['bones']==m['rig']['135'];raw=(folder/(f0['name']+'.rgba')).read_bytes();assert H(raw)==f0['capture']['sha'];im[mode]=np.frombuffer(raw,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3]
  st=np.all(im['stock']==col,axis=-1);up=np.all(im['upper135']==col,axis=-1);um=np.all(im['upper-middle135']==col,axis=-1)
  new=up&~st;lost=st&~up;boundary=up&~binary_erosion(up,iterations=2);fi,depth,bc=fast(c);valid=(fi>=0)&np.isfinite(depth)&up
  # Separate native newly visible components; exclude anti-aliased pixels
  # because actual flat ID colors exactly identify the tissue at pixel center.
  lab,n=label(new);comps=[]
  for j in range(1,n+1):
   ma=lab==j;N=int(ma.sum())
   if N<20:continue
   keep=ma&valid;yy,xx=np.where(keep);counts={}
   for key,col0 in legend.items():
    cnt=int((ma&np.all(im['stock']==np.array(col0),axis=-1)).sum())
    if cnt:counts[key]=cnt
   comps.append({'component':j,'pixels':N,'matched':int(keep.sum()),'bbox':[int(xx.min()),int(yy.min()),int(xx.max()),int(yy.max())]if len(xx)else None,'boundaryPixels':int((ma&boundary).sum()),'stockIds':dict(sorted(counts.items(),key=lambda x:-x[1])),'coveredByMiddleAddition':int((ma&~um).sum()),'thicknessPxMax':float(distance_transform_edt(ma).max())})
   for i0 in np.flatnonzero(keep.ravel()):
    y,x=np.unravel_index(i0,keep.shape);i=int(fi[y,x]);w=bc[y,x];samples.append((yaw,j,int(x),int(y),i,*map(float,w),int(boundary[y,x]),int(um[y,x])))
  for y,x in zip(*np.where(boundary&valid&binary_dilation(lost,iterations=4))):
   i=int(fi[y,x]);w=bc[y,x];lostBorder.append((yaw,-1,int(x),int(y),i,*map(float,w),1,int(um[y,x])))
  rows.append({'yaw':yaw,'stockPixels':int(st.sum()),'upperPixels':int(up.sum()),'new':int(new.sum()),'lost':int(lost.sum()),'matchedCandidatePixels':int(valid.sum()),'candidateNewRegions':sorted(comps,key=lambda x:-x['pixels'])})
out=np.asarray(samples,'<f8');np.savez_compressed(C/'upper-new-visible0930.npz',rows=out,lostBoundary=np.asarray(lostBorder,'<f8'));p=C/'upper-new-visible0930.npz'
q={'scope':__doc__,'decodedSHA':r['decodedSHA'],'facesSHA':r['facesSHA'],'fields':['yaw','component','pixelX','pixelY','candidateChild','bary0','bary1','bary2','visibleBoundaryBand','stillUpperWithMiddle'],'rows':rows,'sampleCount':len(out),'lostBoundarySampleCount':len(lostBorder),'sampleArchiveSHA':H(p.read_bytes()),'releaseReady':False}
(D/'upper-native-boundary0930.json').write_text(json.dumps(q,indent=2));print([(x['yaw'],x['new'],x['lost'],[(r['component'],r['pixels'],r['bbox'],r['stockIds'])for r in x['candidateNewRegions'][:5]])for x in rows],flush=True)
