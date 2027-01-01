"""Source-linked actual native deltoid/bone rim diagnosis at measured135.
Use independent exact stock 17-muscle replay and pinned atlas bones to
project the visible ID boundary to the same source triangles. Screen
adjacent bone pixels are not presumed missing anatomical coverage.
Distinguish original rigid model attachment from deformable shape.
No geometry change, no clinical/release claim."""
from pathlib import Path
import numpy as np,hashlib,json,gzip,ctypes as ct,importlib.util
from scipy.ndimage import distance_transform_edt,label
from scipy.spatial.transform import Rotation
from PIL import Image,ImageDraw
R=Path('research/20270101-1030');C=Path('../grid1030/middle-ci');P=Path('/tmp/stock-midpoint0030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(P/'receipt.json'));ref=json.load(gzip.open('research/20270101-0030/stock-midpoint-receipt0030.json.gz'));assert sr==ref and sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones']
atlas={x['id']:x for x in json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'))['verified']}
lib=ct.CDLL(str(Path('../grid1030/fast-raster.so').resolve()));fptr=lib.raster;p=ct.c_void_p;fptr.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fptr.restype=None
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
bones={'clavicle':'FMA13322','scapula':'FMA13395','humerus':'FMA23130'}
muscles={'v60DeltAnt':'clavicle','v60DeltMid':'scapula','v60DeltPost':'scapula'}
def tx(X,k):
 r=rig[k];return Rotation.from_quat(r['q']).apply(X-np.array(r['rest'])/S)+np.array(r['p'])/S
def inv(X,k):
 r=rig[k];return Rotation.from_quat(r['q']).inv().apply(X-np.array(r['p'])/S)+np.array(r['rest'])/S
def raw(q,root,t,d=3):
 b=(root/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,t).reshape(-1,d)
def fast(V,F,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V*S-np.array(c['target']);v=np.ascontiguousarray(np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z],'<f8');f=np.ascontiguousarray(F,'<u4')
 d=np.empty((c['h'],c['w']),'<f8');i=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fptr(v.ctypes.data,f.ctypes.data,len(f),0,0,c['w'],c['h'],d.ctypes.data,i.ctypes.data,b.ctypes.data);return i,d,b
def bone(k):
 id=bones[k];b=(Path('/tmp/atlas0530')/(id+'.stl')).read_bytes();assert H(b)==atlas[id]['sha256'];N=int.from_bytes(b[80:84],'little');dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(b,dtype=dt,offset=84,count=N)['v'].astype(float).reshape(-1,3);u,F=np.unique(v,axis=0,return_inverse=True);F=F.reshape(-1,3).astype('<u4');X=np.c_[-(u[:,0]+14),1.70/S+u[:,2]-1341,u[:,1]+72+.08/S];return X,tx(X,k),F
BM={k:bone(k)for k in bones};MM={}
for k,a in muscles.items():
 r=next(x for x in sr['source']if x['id']==k);X=raw(r['files']['rest'],P/'reference','<f4').astype(float)/S;F=raw(r['files']['faces'],P/'reference','<u4');V=raw(pose['files'][k],P,'<f4').astype(float)/S;w=raw(r['files']['weights'],P/'reference','<f4',1).ravel()
 A=X[F];B=V[F];N=lambda x:np.linalg.norm(x,axis=-1);e0=N(A-A[:,[1,2,0]]);e1=N(B-B[:,[1,2,0]]);a0=N(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));a1=N(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));assert (e0>0).all()and(a0>0).all();er=e1/e0;ar=a1/a0;bad=((er<.5)|(er>2)).any(1)|(ar<.5)|(ar>2);owner=np.full(len(F),-1,int);owner[(w[F]==0).all(1)]=0;owner[(w[F]==1).all(1)]=1
 MM[k]=(X,V,F,w,er,ar,bad,owner)
Q=lambda x:np.quantile(x,[0,.25,.5,.75,.95,1]).tolist()if len(x) else []
rows=[];witness=[];images=[]
for art in json.load(open(C/'artifacts.json')):
 p=C/art['group'];assert H((C/(art['group']+'.zip')).read_bytes())==art['sha256'];rep=json.load(open(p/'receipt.json'));assert rep['complete'];legend=rep['legend']
 for yaw in sorted({f['yaw']for f in rep['frames']}):
  f=next(x for x in rep['frames']if x['yaw']==yaw and x['mode']=='middle-original' and x['pass']=='identifier');c=f['camera'];assert f['bones']==rig;rawb=(p/(f['name']+'.rgba')).read_bytes();assert H(rawb)==f['capture']['sha'];im=np.frombuffer(rawb,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3]
  normalname=f['name'].replace('-identifier','-normal');normal=Image.open(p/(normalname+'.png')).convert('RGB');mark=ImageDraw.Draw(normal)
  bproj={k:fast(BM[k][1],BM[k][2],c)for k in bones}
  for k,a in muscles.items():
   X,V,F,w,er,ar,bad,owner=MM[k];col=np.array(legend['muscle:right:'+k]);ma=np.all(im==col,axis=-1)
   if not ma.any():continue
   fi,dep,bc=fast(V,F,c);match=ma&(fi>=0)&np.isfinite(dep);vis=fi[match];glob={'visiblePixels':int(ma.sum()),'matched':int(match.sum()),'visibleBadTrianglePixels':int(bad[vis].sum()),'meshBadFaces':int(bad.sum()),'meshFaces':len(F)}
   for b in bones:
    ba=np.all(im==np.array(legend['bone:right:'+b]),axis=-1)
    if not ba.any():continue
    gap,nearest=distance_transform_edt(~ba,return_indices=True);mask=match&(gap<=3)&(gap>0);I=np.flatnonzero(mask);yy,xx=np.unravel_index(I,mask.shape);f0=fi[yy,xx];bc0=bc[yy,xx];iy,ix=nearest[:,yy,xx];bfi,bd,bb=bproj[b];good=(bfi[iy,ix]>=0)&np.isfinite(bd[iy,ix]);yy,xx,f0,bc0,iy,ix=[v[good]for v in (yy,xx,f0,bc0,iy,ix)]
    if not len(f0):continue
    # Project corresponding original and posed visible muscle point and adjacent bone point.
    sx=np.einsum('ij,ijk->ik',bc0,X[F[f0]]);px=np.einsum('ij,ijk->ik',bc0,V[F[f0]]);bw=bb[iy,ix];bf=bfi[iy,ix];BX,BV,BF=BM[b];sb=np.einsum('ij,ijk->ik',bw,BX[BF[bf]]);pb=np.einsum('ij,ijk->ik',bw,BV[BF[bf]])
    with nd.Mesh(BX,BF)as M:ds,_,_,sf,_=M.query(sx,threads=3);dp,_,_,pf,_=M.query(inv(px,b),threads=3)
    valid=(sf==0)&(pf==0);rigid=owner[f0]>=0;err=np.full(len(f0),np.nan)
    for oi,nm in [(0,a),(1,'humerus')]:
     t=owner[f0]==oi
     if t.any():err[t]=np.linalg.norm(tx(sx[t],nm)-px[t],axis=1)
    # Sampling deduplicates 1mm source coordinate, only for future local shape guide.
    seen={};w0=np.einsum('ij,ij->i',bc0,w[F[f0]])
    for i0 in range(len(f0)):
     key=tuple(np.floor(sx[i0]).astype(int))
     if key not in seen or (bad[f0[i0]],dp[i0]-ds[i0])>(bad[f0[seen[key]]],dp[seen[key]]-ds[seen[key]]):seen[key]=i0
    for j in seen.values():
     witness.append(dict(yaw=yaw,muscle=k,bone=b,pixel=[int(xx[j]),int(yy[j])],bonePixel=[int(ix[j]),int(iy[j])],stockFace=int(f0[j]),bary=bc0[j].tolist(),sourceMm=sx[j].tolist(),posedMm=px[j].tolist(),boneSourceMm=sb[j].tolist(),bonePosedMm=pb[j].tolist(),sourceSignedMm=float(ds[j]),actualSignedMm=float(dp[j]),weight=float(w0[j]),allOwner=int(owner[f0[j]]),shapeViolation=bool(bad[f0[j]]),edgeRatio=er[f0[j]].tolist(),areaRatio=float(ar[f0[j]]),uncertain=not bool(valid[j])))
    # Overlay diagnostic visible boundary point bands, not modification to native screenshot.
    for i0 in range(0,len(xx),2):
     color='#ffcc33'if rigid[i0]else('#ff55ff'if bad[f0[i0]]else'#33e0ff');mark.point((int(xx[i0]),int(yy[i0])),fill=color)
    rows.append(dict(view=yaw,muscle=k,bone=b,**glob,adjacentPixels=len(f0),unmatchedBoneProjection=int(len(I)-len(f0)),uniqueSourceBins=len(seen),fullyRigidOrigin=int((owner[f0]==0).sum()),fullyRigidInsertion=int((owner[f0]==1).sum()),rigidTransportMaxMm=float(np.nanmax(err))if rigid.any()else None,freeOrMixed=int((~rigid).sum()),badShapePixels=int(bad[f0].sum()),badShapeFreePixels=int((bad[f0]&~rigid).sum()),sourceSignedMm=Q(ds[valid]),actualSignedMm=Q(dp[valid]),sourceNearActualFar=int((valid&(abs(ds)<=1)&(dp>2)&(dp-ds>1)).sum()),sourceNearActualFarFree=int((valid&~rigid&(abs(ds)<=1)&(dp>2)&(dp-ds>1)).sum()),edgeMinRatio=Q(er[f0].min(1)),edgeMaxRatio=Q(er[f0].max(1)),areaRatio=Q(ar[f0]),adjacentPixel3DSeparationMm=Q(np.linalg.norm(px-pb,axis=1)),sourcePointSeparationMm=Q(np.linalg.norm(sx-sb,axis=1))))
  images.append((yaw,normal))
out=Image.new('RGB',(740*2,650*2),'white');dr=ImageDraw.Draw(out)
for i,(yaw,im)in enumerate(images):out.paste(im,((i%2)*740,(i//2)*650+25));dr.text(((i%2)*740+4,(i//2)*650+4),f'Yaw {yaw} rigid=yellow strained=magenta other=cyan',fill='black')
out.thumbnail((1400,1200));out.save(R/'deltoid-visible-rim1030.jpg',quality=85)
rawb=json.dumps(witness,separators=(',',':')).encode();archive=gzip.compress(rawb,mtime=0);(R/'deltoid-rim-witness1030.json.gz').write_bytes(archive)
q=dict(scope=__doc__,rows=rows,witnessCount=len(witness),witnessGzipSHA=H(archive),releaseReady=False);(R/'deltoid-visible-rim1030.json').write_text(json.dumps(q,indent=2));print('witnesses',len(witness));print([(x['view'],x['muscle'],x['bone'],x['adjacentPixels'],x['fullyRigidOrigin'],x['fullyRigidInsertion'],x['badShapeFreePixels'],x['sourceNearActualFarFree'])for x in rows])
