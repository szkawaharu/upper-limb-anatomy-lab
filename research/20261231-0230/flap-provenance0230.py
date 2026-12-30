"""CPU orthographic projection of measured stock upper trapezius, compared
with actual WebKit visibility ablation pixels. Diagnostic source triangle
provenance; no GPU pixel identity, clinical conclusion, or new acceptance."""
from pathlib import Path
import json,numpy as np,hashlib
from PIL import Image,ImageDraw
from collections import Counter
D=Path('work0230trap');R=Path('/tmp/stock-trap0230');A=D/'ablation';r=json.load(open(A/'receipt.json'));sr=json.load(open(R/'receipt.json'));p=next(x for x in sr['source']if x['id']=='v59TrapUpper');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
def rd(d,x,t):b=(d/x['name']).read_bytes();assert H(b)==x['sha'];return np.frombuffer(b,t).reshape(-1,3)
X=rd(R/'reference',p['files']['rest'],'<f4').astype(float);F=rd(R/'reference',p['files']['faces'],'<u4')
def project(V,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V-np.asarray(c['target'])
 return np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z]
def raster(V,F,roi):
 x0,y0,x1,y1=roi;D=np.full((y1-y0,x1-x0),-np.inf);I=np.full(D.shape,-1,int);T=V[F];lo=np.floor(T[:,:,:2].min(1)).astype(int);hi=np.ceil(T[:,:,:2].max(1)).astype(int);ok=np.flatnonzero((lo[:,0]<x1)&(lo[:,1]<y1)&(hi[:,0]>=x0)&(hi[:,1]>=y0))
 for i in ok:
  u,v=T[i,0],T[i,1];w=T[i,2];a=v-u;b=w-u;den=a[0]*b[1]-a[1]*b[0]
  if den==0:continue
  L=np.maximum(lo[i],[x0,y0]);H=np.minimum(hi[i],[x1-1,y1-1])
  if np.any(L>H):continue
  yy,xx=np.mgrid[L[1]:H[1]+1,L[0]:H[0]+1];dx=xx+.5-u[0];dy=yy+.5-u[1];s=(dx*b[1]-dy*b[0])/den;t=(a[0]*dy-a[1]*dx)/den;inside=(s>=-1e-12)&(t>=-1e-12)&(s+t<=1+1e-12);d=u[2]+s*a[2]+t*b[2]
  Y=yy-y0;X0=xx-x0;good=inside&(d>D[Y,X0]);D[Y[good],X0[good]]=d[good];I[Y[good],X0[good]]=i
 return I,D
roi=(335,157,403,203);x0,y0,x1,y1=roi;rows=[]
for a,j,k in [(30,0,1),(60,8,9)]:
 pose=next(x for x in sr['poses']if x['angle']==a);V=rd(R,pose['files']['v59TrapUpper'],'<f4').astype(float);c=r['frames'][j]['camera'];im=np.asarray(Image.open(A/f'ablation-{j}.png').convert('RGBA'));hidden=np.asarray(Image.open(A/f'ablation-{k}.png').convert('RGBA'));bg=im[30,700,:3].astype(int);fg=lambda x:np.any(np.abs(x.astype(int)-bg)>4,axis=2);actual=fg(im[y0:y1,x0:x1,:3])&~fg(hidden[y0:y1,x0:x1,:3]);I,Z=raster(project(V,c),F,roi);match=actual&(I>=0);C=Counter(I[match].tolist());faces=sorted(C);verts=np.unique(F[faces]);T0=X[F[faces]];T1=V[F[faces]];areas=lambda T:np.linalg.norm(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]),axis=1)/2
 E0=np.linalg.norm(T0-T0[:,[1,2,0]],axis=2);E1=np.linalg.norm(T1-T1[:,[1,2,0]],axis=2);A0=areas(T0);A1=areas(T1);rat=A1/np.maximum(A0,1e-30);er=E1/np.maximum(E0,1e-30)
 o={'angle':a,'roi':roi,'actualRemovedForeground':int(actual.sum()),'cpuProjectedTrapCoverage':int((I>=0).sum()),'actualRemovedCovered':int(match.sum()),'coverageRecall':float(match.sum()/actual.sum()),'sourceTriangleIDs':faces,'trianglePixelCounts':{str(k):int(v)for k,v in C.items()},'sourceVertexIDs':verts.tolist(),'maxAreaRatio':float(rat.max()),'minAreaRatio':float(rat.min()),'maxEdgeRatio':float(er.max()),'minEdgeRatio':float(er.min()),'areaRatioOver2':int((rat>2).sum()),'areaRatioBelowHalf':int((rat<.5).sum()),'edgeRatioOver2':int((er>2).sum()),'edgeRatioBelowHalf':int((er<.5).sum()),'stockPoseSHA':pose['files']['v59TrapUpper']['sha'],'sourceRestSHA':p['files']['rest']['sha'],'sourceFacesSHA':p['files']['faces']['sha'],'topPixelFaces':C.most_common(20)}
 out=im[y0:y1,x0:x1,:3].copy();out[match]=(out[match]*.35+np.array([30,220,90])*.65).astype('u1');Image.fromarray(out).resize(((x1-x0)*5,(y1-y0)*5)).save(D/f'flap-source-{a}-overlay.png')
 rows.append(o)
(D/'flap-provenance0230.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2));print([(x['angle'],x['coverageRecall'],len(x['sourceTriangleIDs']),len(x['sourceVertexIDs']),x['maxAreaRatio'],x['minAreaRatio'],x['maxEdgeRatio'],x['minEdgeRatio'])for x in rows])
