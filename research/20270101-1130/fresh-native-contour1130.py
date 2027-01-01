"""Actual fresh broad diagnostic against prior exact native stock comparator.
Quantify outer contour and map stock-muscle-to-fresh-bone reveal to original
raw source/bone. Only source-near drift becomes a soft source-frame guide;
occlusion/stock coverage itself is not an anatomical requirement."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,ctypes as ct,importlib.util
from scipy.ndimage import distance_transform_edt
from scipy.spatial.transform import Rotation
from PIL import Image,ImageDraw
D=Path('research/20270101-1130');O=Path('research/20270101-1100');C=Path('../grid1130/native-ci');R=Path('/tmp/stock-midpoint0030');P=Path('../grid1500/deltoid-raw');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(R/'receipt.json'));assert sr==json.load(gzip.open('research/20270101-0030/stock-midpoint-receipt0030.json.gz'));pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones'];z=np.load(O/'shared-contour-sourcefit1100.npz')
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
lib=ct.CDLL(str(Path('../grid1130/fast-raster.so').resolve()));fn=lib.raster;p=ct.c_void_p;fn.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fn.restype=None
def raster(V,F,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V*S-np.array(c['target']);v=np.ascontiguousarray(np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z],'<f8');f=np.ascontiguousarray(F,'<u4');d=np.empty((c['h'],c['w']),'<f8');i=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fn(v.ctypes.data,f.ctypes.data,len(f),0,0,c['w'],c['h'],d.ctypes.data,i.ctypes.data,b.ctypes.data);return i,d,b
def rd(p,t,h,d=3):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,d)
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
ix={x['id']:x for x in json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'))['verified']};bones={}
for k,f in [('scapula','FMA13395'),('humerus','FMA23130'),('clavicle','FMA13322')]:
 b=(Path('/tmp/atlas0530')/(f+'.stl')).read_bytes();assert H(b)==ix[f]['sha256'];N=int.from_bytes(b[80:84],'little');dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(b,dtype=dt,offset=84,count=N)['v'].astype(float).reshape(-1,3);u,F=np.unique(v,axis=0,return_inverse=True);F=F.reshape(-1,3).astype('<u4');B=np.c_[-(u[:,0]+14),1.7/S+u[:,2]-1341,u[:,1]+72+.08/S];r=rig[k];rot=Rotation.from_quat(r['q']);bp=np.asarray(r['p'])/S;br=np.asarray(r['rest'])/S;bones[k]=(B,F,rot,bp,br)
def q(x):return np.quantile(x,[0,.25,.5,.75,.95,1]).tolist()if len(x)else[]
rows=[];guides=[];outlines=[];images=[];old=json.load(open(O/'posterior-native-contour1100.json'))
for a in json.load(open(C/'artifacts.json')):
 g=str(a['group']);p=C/g;assert H((C/(g+'.zip')).read_bytes())==a['sha256'];rep=json.load(open(p/'receipt.json'));assert rep['complete'];leg=rep['legend'];yaw=int(g);f0=next(f for f in rep['frames']if f['mode']=='stock135'and f['pass']=='identifier');f1=next(f for f in rep['frames']if f['mode']=='clear135'and f['pass']=='identifier');assert f0['camera']==f1['camera']and f0['bones']==f1['bones']==rig
 c=f0['camera'];im=[]
 for f in [f0,f1]:
  b=(p/(f['name']+'.rgba')).read_bytes();assert H(b)==f['capture']['sha'];im.append(np.frombuffer(b,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3])
 col=np.array(list(leg.values()),'u4');lut=np.zeros(1<<24,'u1');lut[(col[:,0]<<16)|(col[:,1]<<8)|col[:,2]]=1;v=im[0].astype('u4');bg=lut[(v[:,:,0]<<16)|(v[:,:,1]<<8)|v[:,:,2]]==0;gap=distance_transform_edt(bg);img=Image.open(p/f'lip-{yaw}-clear135-normal.png').convert('RGB');dr=ImageDraw.Draw(img)
 for k in ['v60DeltMid','v60DeltPost']:
  st=next(x for x in sr['source']if x['id']==k);s0=st['files']['rest'];sf=st['files']['faces'];sp=pose['files'][k];X=rd(R/'reference'/s0['name'],'<f4',s0['sha']).astype(float)/S;F=rd(R/'reference'/sf['name'],'<u4',sf['sha']);V=rd(R/sp['name'],'<f4',sp['sha']).astype(float)/S;sw=st['files']['weights'];W=rd(R/'reference'/sw['name'],'<f4',sw['sha'],1).ravel()
  RX=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;RF=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);parent=np.fromfile(P/f'{k}-parent.bin','<u4');rw=W[parent]
  co=np.array(leg['muscle:right:'+k]);m0=np.all(im[0]==co,axis=-1);m1=np.all(im[1]==co,axis=-1);outer=m1&~m0&bg&(gap>3);prev=next(x for x in old['rows']if x['view']==yaw and x['muscle']==k)
  outlines.append(dict(view=yaw,muscle=k,oldRawOuterPixels=prev['rawOnlyOuterPixelsBeyond3'],freshOuterPixels=int(outer.sum()),oldMaxOuterPx=prev['distanceBeyondOldSilhouettePx'][-1]if prev['distanceBeyondOldSilhouettePx']else 0,freshMaxOuterPx=float(gap[outer].max(initial=0))))
  fi,dep,bw=raster(V,F,c)
  for bone,(B,BF,rot,bp,br)in bones.items():
   bm=np.all(im[1]==np.array(leg['bone:right:'+bone]),axis=-1);mask=m0&bm&(fi>=0)&np.isfinite(dep);yy,xx=np.where(mask);N=len(xx)
   if not N:continue
   i=fi[yy,xx];SX=np.einsum('ij,ijk->ik',bw[yy,xx],X[F[i]])
   with nd.Mesh(RX,RF)as M:dist,rf,rb,flags,_=M.query(SX,threads=3)
   raw=np.einsum('ij,ijk->ik',rb,RX[RF[rf]]);proj=np.linalg.norm(raw-SX,axis=1);j,w=weights(raw,z['lo'],z['n'],float(z['step']));Y=np.einsum('ij,ijk->ik',w,z['field'][j]);target=rot.apply(raw-br)+bp;true=np.all(rw[RF[rf]]==0,axis=1)|np.all(rw[RF[rf]]==1,axis=1)
   with nd.Mesh(B,BF)as M:
    ds,_,_,fls,_=M.query(raw,threads=3);df,_,_,flf,_=M.query(rot.inv().apply(Y-bp)+br,threads=3)
   good=(fls==0)&(flf==0)&(proj<.6);near=good&(abs(ds)<=1)&(df>2)&(df-ds>1)&~true
   seen={}
   for t in np.flatnonzero(near):
    key=tuple(np.floor(raw[t]/2).astype(int))
    if key not in seen or df[t]-ds[t]>df[seen[key]]-ds[seen[key]]:seen[key]=t
   for t in seen.values():
    guides.append(dict(view=yaw,muscle=k,bone=bone,pixel=[int(xx[t]),int(yy[t])],rawSourceTriangle=int(rf[t]),rawBary=rb[t].tolist(),rawSourceMm=raw[t].tolist(),freshFailedActualMm=Y[t].tolist(),targetOriginalBoneFrameMm=target[t].tolist(),sourceSignedMm=float(ds[t]),freshSignedMm=float(df[t]),rawWeight=float(rb[t]@rw[RF[rf[t]]]),rawOwner=False))
   for t in range(0,N,4):dr.point((int(xx[t]),int(yy[t])),fill='#55e8ec'if near[t]else'#ffcc66')
   rows.append(dict(view=yaw,muscle=k,bone=bone,revealedStockPixels=N,validSourceMapping=int(good.sum()),rawProjectionMm=q(proj),sourceSignedMm=q(ds[good]),freshSignedMm=q(df[good]),sourceNearActualFarFree=int(near.sum()),sourceNearBins=len(seen),sourceNearOriginal=int((good&(abs(ds)<=1)).sum()),sourceFarOriginal=int((good&(abs(ds)>5)).sum()),fullyRigidOriginal=int(true.sum())))
 images.append((yaw,img))
raw=gzip.compress(json.dumps(guides,separators=(',',':')).encode(),mtime=0);(D/'fresh-native-bone-reveal-guides1130.json.gz').write_bytes(raw);report=dict(scope=__doc__,rows=rows,outlines=outlines,guideCount=len(guides),guideGzipSHA=H(raw),releaseReady=False);(D/'fresh-native-contour1130.json').write_text(json.dumps(report,indent=2))
out=Image.new('RGB',(740*len(images),645),'white');dr=ImageDraw.Draw(out)
for i,(y,im0)in enumerate(images):out.paste(im0,(i*740,22));dr.text((i*740+4,4),f'{y}: cyan=source-near free drift; yellow=other occlusion change',fill='black')
out.thumbnail((1500,600));out.save(D/'fresh-native-bone-reveal1130.jpg',quality=88)
print(outlines);print([(r['view'],r['muscle'],r['bone'],r['revealedStockPixels'],r['sourceNearActualFarFree'],r['sourceFarOriginal'],r['sourceNearBins'])for r in rows]);print('guides',len(guides))
