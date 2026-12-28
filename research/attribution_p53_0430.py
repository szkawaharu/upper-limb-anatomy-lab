"""Attribute actual p53 visible shoulder flap to stock CPU-deformed muscle faces.
Projected nearest amongst 17 muscle surfaces only; independent color in actual
WebGL1 frames corroborates visibility. No medical or full-geometry certification."""
from pathlib import Path
import json,hashlib,collections
import numpy as np
from PIL import Image,ImageDraw
from scipy.ndimage import binary_erosion
P=Path('recovery1229-0430/p53');R=json.loads((P/'receipt.json').read_text());H=lambda b:hashlib.sha256(b).hexdigest()
ids=['v60DeltMid','v60DeltPost','v60DeltAnt','v59TrapUpper','v59Lat']
def mask(rgb):
 rr,gg,bb=rgb.astype(float).transpose(2,0,1)
 return {
 ids[0]:(gg>1.5*rr)&(gg>1.5*bb)&(gg>65),
 ids[1]:(rr>1.5*gg)&(bb>1.5*gg)&(rr>65)&(bb>65)&(abs(rr-bb)<.55*np.maximum(rr,bb)),
 ids[2]:(gg>1.5*rr)&(bb>1.5*rr)&(gg>65)&(bb>65)&(abs(gg-bb)<.55*np.maximum(gg,bb)),
 ids[3]:(rr>1.5*bb)&(gg>1.5*bb)&(rr>65)&(gg>65)&(abs(rr-gg)<.55*np.maximum(rr,gg)),
 ids[4]:(bb>1.5*rr)&(bb>1.45*gg)&(bb>65)}
def read(row,k,dtype):
 f=row[k];b=(P/f['file']).read_bytes();assert H(b)==f['sha'] and len(b)==f['bytes'];return np.frombuffer(b,dtype)
def stats(x):
 if not len(x):return {}
 return {k:float(v) for k,v in zip(['min','p05','median','p95','max'],np.quantile(x,[0,.05,.5,.95,1]))}
def areas(v,f):return np.linalg.norm(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]),axis=1)
def er(v,f):return np.linalg.norm(v[f[:,[1,2,0]]]-v[f[:,[0,1,2]]],axis=-1)
def proj(v,Q,w,h):
 t=np.c_[v,np.ones(len(v))]@Q;t=t[:,:3]/t[:,3,None];return np.c_[(.5+.5*t[:,0])*w,(.5-.5*t[:,1])*h,-t[:,2]]
def hit(px,py,T,L,U,owner,index,names):
 ii=np.flatnonzero((L[:,0]<=px)&(U[:,0]>=px)&(L[:,1]<=py)&(U[:,1]>=py))
 if not len(ii):return None
 t=T[ii];p=t[:,0,:2];u=t[:,1,:2]-p;v=t[:,2,:2]-p;w=np.array([px,py])-p
 cp=lambda a,b:a[:,0]*b[:,1]-a[:,1]*b[:,0];den=cp(u,v);good=np.abs(den)>1e-12;bu=np.divide(cp(w,v),den,out=np.zeros_like(den),where=good);bv=np.divide(cp(u,w),den,out=np.zeros_like(den),where=good);ok=good&(bu>=-1e-7)&(bv>=-1e-7)&(bu+bv<=1+1e-7)
 if not ok.any():return None
 z=t[:,0,2]+bu*(t[:,1,2]-t[:,0,2])+bv*(t[:,2,2]-t[:,0,2]);k=np.argmax(np.where(ok,z,-np.inf));v=ii[k]
 return {'id':names[owner[v]],'face':int(index[v]),'barycentric':[float(1-bu[k]-bv[k]),float(bu[k]),float(bv[k])]}
rows=[];panel=[]
for f in R['frames']:
 e=f['elev'];a=f['prep'];w,h=a['camera']['w'],a['camera']['h'];Q=np.array(a['pv']).reshape(4,4);GH=proj(np.array([a['bones']['humerus']['p']]),Q,w,h)[0,:2]
 n=np.asarray(Image.open(P/f'{e}-normal.png').convert('RGB'));im=np.asarray(Image.open(P/f'{e}-shoulder.png').convert('RGB'));diff=(abs(im.astype(float)-n)>15).any(2)
 src=next(x for x in R['source'] if x['elev']==e);assert src['meta']['bones']==a['bones'];meshes={};names=[];TT=[];LL=[];UU=[];OO=[];II=[]
 xmin=max(0,int(GH[0]-.16*h));xmax=min(w,int(GH[0]-.005*h));ymin=max(0,int(GH[1]-.1*h));ymax=min(h,int(GH[1]+.14*h));roi=np.zeros((h,w),bool);roi[ymin:ymax,xmin:xmax]=True
 for row in src['rows']:
  id=row['id'];X=read(row,'rest','<f4').reshape(-1,3).astype(float);Y=read(row,'positions','<f4').reshape(-1,3).astype(float);F=read(row,'faces','<u4').reshape(-1,3).astype(int);wt=read(row,'weights','<f4')
  pin=(wt==0)|(wt==1);meshes[id]=(X,Y,F,wt,pin,row)
  p=proj(Y,Q,w,h);T=p[F];L=T[:,:,:2].min(1);U=T[:,:,:2].max(1);ok=(U[:,0]>=xmin)&(L[:,0]<xmax)&(U[:,1]>=ymin)&(L[:,1]<ymax);ii=np.flatnonzero(ok)
  names.append(id);TT.append(T[ii]);LL.append(L[ii]);UU.append(U[ii]);OO.append(np.full(len(ii),len(names)-1,dtype=np.int16));II.append(ii)
 T,L,U,owner,index=map(np.concatenate,[TT,LL,UU,OO,II])
 im2=Image.fromarray(im);draw=ImageDraw.Draw(im2);draw.rectangle((xmin,ymin,xmax,ymax),outline='white',width=2)
 for id,m in mask(im).items():
  if id not in ids[:3]:continue
  m=binary_erosion(m&diff&roi,iterations=1);pix=np.argwhere(m)
  if len(pix)==0:continue
  # In addition to representative visible shoulder pixels, sample the outermost 15px-equivalent strip.
  minx=int(pix[:,1].min());strip=pix[pix[:,1]<=minx+max(3,int(.012*h))]
  samples=np.concatenate((pix[::max(1,len(pix)//130)],strip[::max(1,len(strip)//100)]),axis=0)
  samples=np.unique(samples,axis=0);hits=[]
  for py,px in samples:
   b=hit(px+.5,py+.5,T,L,U,owner,index,names);matches=b is not None and b['id']==id
   color='white' if matches else '#ff4444';draw.ellipse((px-1,py-1,px+1,py+1),fill=color);hits.append({'x':int(px),'y':int(py),'outer':bool(px<=minx+max(3,int(.012*h))),'hit':b})
  ok=[b for b in hits if b['hit'] and b['hit']['id']==id];fs=np.unique([b['hit']['face'] for b in ok]).astype(int);outerFs=np.unique([b['hit']['face'] for b in ok if b['outer']]).astype(int);X,Y,F,wt,pin,defn=meshes[id];A0=areas(X,F);A=areas(Y,F);ar=A/np.maximum(A0,1e-20);ee=er(Y,F)/np.maximum(er(X,F),1e-20)
  def summarize_faces(ff):
   vv=np.unique(F[ff]);return {'faces':len(ff),'vertices':len(vv),'fixedVertices':int(pin[vv].sum()),'allFixedFaces':int(pin[F[ff]].all(1).sum()),'shapeBadFaces':int(((ar[ff]<.5)|(ar[ff]>2)).sum()),'badEdgeFaces':int(((ee[ff]<.5)|(ee[ff]>2)).any(1).sum()),'areaRatio':stats(ar[ff]),'edgeRatio':stats(ee[ff].ravel()),'faceIndices':ff.tolist(),'verticesIndices':vv.tolist()}
  row={'elev':e,'plane':a['fullPose']['plane'],'id':id,'roi':[xmin,ymin,xmax,ymax],'GH':GH.tolist(),'pixelCount':len(pix),'outerPixelCount':len(strip),'minX':minx,'screenTipExtentFromGHWorld':float((GH[0]-minx)*a['camera']['zoom']/h),'samples':len(hits),'matches':len(ok),'hitCounts':dict(collections.Counter(b['hit']['id'] if b['hit'] else 'none' for b in hits)),'visible':summarize_faces(fs),'outer':summarize_faces(outerFs),'stockWholeAreaBad':int(((ar<.5)|(ar>2)).sum()),'stockWholeEdgeBadFaces':int(((ee<.5)|(ee>2)).any(1).sum()),'imageSHA':H((P/f'{e}-shoulder.png').read_bytes()),'samplesRows':hits}
  rows.append(row);print(e,id,'match',len(ok),'/',len(hits),'outer',row['outer']['faces'],'areaBad',row['outer']['shapeBadFaces'],'fixed',row['outer']['fixedVertices'],'outer ratios',row['outer']['areaRatio'],flush=True)
 panel.append((e,im2.crop((xmin,ymin,xmax,ymax))))
out={'scope':__doc__,'receiptSha256':H((P/'receipt.json').read_bytes()),'rows':rows,'complete':True,'releaseReady':False}
(P/'visible-attribution.json').write_text(json.dumps(out,indent=2))
C=Image.new('RGB',(1250,440),'#e8edf3');d=ImageDraw.Draw(C)
for i,(e,im) in enumerate(panel):
 im.thumbnail((240,405));C.paste(im,(i*250+5+(240-im.width)//2,28));d.text((i*250+5,7),f'{e} deg p53 | sampled faces',fill='#111827')
C.save(P/'p53-attribution-review.jpg',quality=92)

