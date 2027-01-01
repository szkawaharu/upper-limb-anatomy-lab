"""Map actual raw-chart-only silhouette pixels to immutable original
deltoid source points and compare same raw-bary stock parent positions.
Stock is a visible comparator, not an anatomical truth or new attachment.
No deformation, clinical claim, or release."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,ctypes as ct
from PIL import Image,ImageDraw
from scipy.ndimage import distance_transform_edt
G=Path('../grid1100');D=Path('research/20270101-1100');C=G/'native-ci';R=Path('/tmp/stock-midpoint0030');P=G/'posterior-proximal-h3-base1030-parts';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(R/'receipt.json'));assert sr==json.load(gzip.open('research/20270101-0030/stock-midpoint-receipt0030.json.gz'));pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones']
lib=ct.CDLL(str(Path('../grid1030/fast-raster.so').resolve()));fn=lib.raster;p=ct.c_void_p;fn.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fn.restype=None
def raster(V,F,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V*S-np.array(c['target']);v=np.ascontiguousarray(np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z],'<f8');f=np.ascontiguousarray(F,'<u4');d=np.empty((c['h'],c['w']),'<f8');i=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fn(v.ctypes.data,f.ctypes.data,len(f),0,0,c['w'],c['h'],d.ctypes.data,i.ctypes.data,b.ctypes.data);return i,d,b
def rd(path,typ,sha,dim=3):
 b=Path(path).read_bytes();assert H(b)==sha;return np.frombuffer(b,typ).reshape(-1,dim)
def quant(x):return np.quantile(x,[0,.25,.5,.75,.95,1]).tolist()if len(x)else[]
def bary(P,T):
 a=T[:,1]-T[:,0];b=T[:,2]-T[:,0];d=P-T[:,0];aa=np.einsum('ij,ij->i',a,a);ab=np.einsum('ij,ij->i',a,b);bb=np.einsum('ij,ij->i',b,b);ad=np.einsum('ij,ij->i',a,d);bd=np.einsum('ij,ij->i',b,d);den=aa*bb-ab*ab;u=(bb*ad-ab*bd)/den;v=(aa*bd-ab*ad)/den;return np.c_[1-u-v,u,v]
rows=[];allguides=[];images=[];rec=json.load(open(P/'receipt.json'));parts={}
for q in rec['rows']:
 k=q['id'];X=rd(P/f'{k}-source-mm.bin','<f8',q['sourceMmSHA']);V=rd(P/f'{k}-decoded.bin','<f8',q['decodedSHA'])/S;F=rd(P/f'{k}-faces.bin','<u4',q['facesSHA']);pa=rd(P/f'{k}-parents.bin','<u4',q['parentSHA'],1).ravel();o=rd(P/f'{k}-source-original.bin','<f8',q['sourceWorldOrMmSHA']);o=np.c_[-(o[:,0]+14),1.7/S+o[:,2]-1341,o[:,1]+72+.08/S];F0=rd(P/f'{k}-source-faces.bin','<u4',q['sourceFacesSHA']);parent=np.fromfile(Path('../grid1500/deltoid-raw')/f'{k}-parent.bin','<u4');s=next(x for x in sr['source']if x['id']==k);w=rd(R/'reference'/s['files']['weights']['name'],'<f4',s['files']['weights']['sha'],1).ravel();p0=pose['files'][k];stock=rd(R/p0['name'],'<f4',p0['sha']).astype(float)/S;assert len(parent)==len(o)
 parts[k]=(X,V,F,pa,o,F0,parent,w,stock)
for a in json.load(open(C/'artifacts.json')):
 g=str(a['group']);p=C/g;assert H((C/(g+'.zip')).read_bytes())==a['sha256'];r=json.load(open(p/'receipt.json'));assert r['complete'];legend=r['legend'];col=np.array(list(legend.values()),'u4');lut=np.zeros(1<<24,'u1');lut[(col[:,0]<<16)|(col[:,1]<<8)|col[:,2]]=1
 yaw=int(g);fs={m:next(x for x in r['frames']if x['mode']==m and x['pass']=='identifier')for m in ['stock135','base135']};c=fs['base135']['camera'];assert fs['stock135']['camera']==c and fs['base135']['bones']==rig
 im={}
 for m,f in fs.items():
  b=(p/(f['name']+'.rgba')).read_bytes();assert H(b)==f['capture']['sha'];im[m]=np.frombuffer(b,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3]
 v=im['stock135'].astype('u4');bg=lut[(v[:,:,0]<<16)|(v[:,:,1]<<8)|v[:,:,2]]==0
 # Native unidentified pixels include background and antialias seams. Require
 # >3px distance to any recognized stock body pixel, avoiding edge noise.
 gap=distance_transform_edt(bg);baseimg=Image.open(p/f'lip-{yaw}-base135-normal.png').convert('RGB');dr=ImageDraw.Draw(baseimg)
 for k,(X,V,F,pa,o,F0,parent,w,stock)in parts.items():
  cc=np.array(legend['muscle:right:'+k]);rawmask=np.all(im['base135']==cc,axis=-1);oldmask=np.all(im['stock135']==cc,axis=-1);new=rawmask&~oldmask;out=new&bg&(gap>3);fi,dep,bw=raster(V,F,c);match=out&(fi>=0)&np.isfinite(dep);yy,xx=np.where(match);ii=fi[yy,xx];sx=np.einsum('ij,ijk->ik',bw[yy,xx],X[F[ii]]);px=np.einsum('ij,ijk->ik',bw[yy,xx],V[F[ii]]);pi=pa[ii];t=o[F0[pi]];b=bary(sx,t);err=np.linalg.norm(np.einsum('ij,ijk->ik',b,t)-sx,axis=1);assert err.max(initial=0)<1e-6 and b.min(initial=0)>-1e-5 and b.max(initial=0)<1.00001
  st=np.einsum('ij,ijk->ik',b,stock[parent[F0[pi]]]);wt=np.einsum('ij,ij->i',b,w[parent[F0[pi]]]);rigid=np.all((w[parent[F0[pi]]]==0),axis=1)|np.all((w[parent[F0[pi]]]==1),axis=1);dist=np.linalg.norm(st-px,axis=1);seen={}
  for i in range(len(sx)):
   key=tuple(np.floor(sx[i]/2).astype(int))
   if key not in seen or gap[yy[i],xx[i]]>gap[yy[seen[key]],xx[seen[key]]]:seen[key]=i
  for i in seen.values():allguides.append(dict(view=yaw,muscle=k,pixel=[int(xx[i]),int(yy[i])],stockSilhouetteDistancePx=float(gap[yy[i],xx[i]]),sourceParent=int(pi[i]),sourceBary=b[i].tolist(),sourceMm=sx[i].tolist(),rawActualMm=px[i].tolist(),sameRawBaryStockMm=st[i].tolist(),sourceWeight=float(wt[i]),allOwner=bool(rigid[i]),rawToStockMm=float(dist[i])))
  for i in range(0,len(xx),4):dr.point((int(xx[i]),int(yy[i])),fill='#55e8ec'if k=='v60DeltPost'else'#f7cf38')
  rows.append(dict(view=yaw,muscle=k,actualRawPixels=int(rawmask.sum()),newAgainstStock=int(new.sum()),rawOnlyOuterPixelsBeyond3=int(out.sum()),matchedOuterPixels=int(match.sum()),unique2MmSourceBins=len(seen),fullyRigidPixels=int(rigid.sum()),distanceBeyondOldSilhouettePx=quant(gap[yy,xx]),sameRawBaryStockDisplacementMm=quant(dist),sourceMinMm=sx.min(0).tolist()if len(sx)else[],sourceMaxMm=sx.max(0).tolist()if len(sx)else[],maxBaryReconstructMm=float(err.max(initial=0))))
 images.append((yaw,baseimg))
archive=gzip.compress(json.dumps(allguides,separators=(',',':')).encode(),mtime=0);(D/'posterior-native-contour-guides1100.json.gz').write_bytes(archive)
out=Image.new('RGB',(740*2,645*2),'white');dr=ImageDraw.Draw(out)
for i,(y,im)in enumerate(images):out.paste(im,((i%2)*740,(i//2)*645+22));dr.text(((i%2)*740+6,(i//2)*645+4),f'View {y}: raw-only silhouette >3 pixels, posterior cyan / middle yellow',fill='black')
out.thumbnail((1300,1200));out.save(D/'posterior-native-contour1100.jpg',quality=88)
q=dict(scope=__doc__,rows=rows,guideCount=len(allguides),archiveSHA=H(archive),releaseReady=False);(D/'posterior-native-contour1100.json').write_text(json.dumps(q,indent=2));print(rows)
