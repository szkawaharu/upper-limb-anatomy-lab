"""Compare actually visible same-source-plane edges in base and candidate native
WebKit readbacks. Conservative actual ID+front triangle/depth witness in
each render; paired normal crops are diagnostic only, not clinical or user
acceptance. Compare newly visible as well as pre-existing visible edges."""
from pathlib import Path
import argparse, ctypes as ct, hashlib,json,numpy as np
from PIL import Image,ImageDraw
p=argparse.ArgumentParser();p.add_argument('actual');p.add_argument('payload');p.add_argument('source');p.add_argument('raster');p.add_argument('out');p.add_argument('--label',default='D2');p.add_argument('--yaws',default='45,90,315,0');a=p.parse_args()
P,T,S,O=map(Path,[a.actual,a.payload,a.source,a.out]);O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(P/'receipt.json'));m=json.load(open(T/'manifest.json'));s=json.load(open(S/'receipt.json'));F0=(S/'middle-faces.bin').read_bytes();pa0=(S/'middle-parents.bin').read_bytes();X0=(S/'middle-source-mm.bin').read_bytes()
assert H(F0)==s['facesSHA'] and H(pa0)==s['parentSHA'] and H(X0)==s['sourceMmSHA']
F=np.frombuffer(F0,'<u4').reshape(-1,3);pa=np.frombuffer(pa0,'<u4');X=np.frombuffer(X0,'<f8').reshape(-1,3)
V=[]
for mode in ['raw135','middle-clear135']:
 row=next(x for x in m['rows'] if x['mode']==mode and x['kind']=='v59TrapMiddle')
 assert (T/row['f']).read_bytes()==F0
 vv=[(T/row[k]).read_bytes()for k in ['hi','lo']]
 assert H(vv[0])==row['highSHA'] and H(vv[1])==row['lowSHA']
 z=np.frombuffer(vv[0],'<f4').astype('f8')+np.frombuffer(vv[1],'<f4')
 assert H(z.tobytes())==row['decodedSHA'];V.append(z.reshape(-1,3))
e=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);f=np.repeat(np.arange(len(F)),3);o=np.lexsort((e[:,1],e[:,0]));e=e[o];f=f[o];assert np.array_equal(e[::2],e[1::2]);e=e[::2];adj=f.reshape(-1,2);same=pa[adj[:,0]]==pa[adj[:,1]];e=e[same];adj=adj[same]
def angle(v):
 u=v[F];n=np.cross(u[:,1]-u[:,0],u[:,2]-u[:,0]);n/=np.linalg.norm(n,axis=1)[:,None];return np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',n[adj[:,0]],n[adj[:,1]]),-1,1)))
source=angle(X);assert source.max()<1e-4
A,B=map(angle,V);sel=np.flatnonzero((A>20)|(B>20))
lib=ct.CDLL(a.raster);fptr=lib.raster;typ=ct.c_void_p;fptr.argtypes=[typ,typ,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,typ,typ,typ];fptr.restype=None
def project(v,c):
 yaw,p=c['yaw'],c['pitch'];z=np.array([np.sin(yaw)*np.cos(p),np.sin(p),np.cos(yaw)*np.cos(p)]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=v-np.asarray(c['target']);return np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z]
frames={x['name']:x for x in r['frames']};mid=lambda name:np.array(r.get('legendByFrame',{}).get(name,r['legend'])['muscle:right:v59TrapMiddle'],'u1')
def img(n):
 im=np.asarray(Image.open(P/(n+'.png')).convert('RGBA'));assert H(im[::-1].tobytes())==frames[n]['capture']['sha'];return im[:,:,:3]
def witness(Q,mask):
 h,w=mask.shape;d=np.empty((h,w),'<f8');fi=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fptr(Q.ctypes.data,F.ctypes.data,len(F),0,0,w,h,d.ctypes.data,fi.ctypes.data,b.ctypes.data)
 screen=Q[e[sel]];valid=np.zeros(len(sel),bool)
 for t in [.2,.5,.8]:
  a=screen[:,0]*(1-t)+screen[:,1]*t;xx=np.floor(a[:,0]).astype(int);yy=np.floor(a[:,1]).astype(int)
  for dy in [-1,0,1]:
   for dx in [-1,0,1]:
    u=xx+dx;v=yy+dy;i=np.flatnonzero((u>=0)&(u<w)&(v>=0)&(v<h));face=fi[v[i],u[i]];ok=mask[v[i],u[i]]&((face==adj[sel[i],0])|(face==adj[sel[i],1]))&(abs(d[v[i],u[i]]-a[i,2])<.0015)
    valid[i[ok]]=True
 return sel[valid]
def counts(ids,arr):return {str(t):int((arr[ids]>t).sum())for t in [20,30,45,60]}
yaws=[int(x)for x in a.yaws.split(',')];assert len(yaws)>0 and set(yaws)<={45,90,315,0}
rows=[];allvis=[set(),set()];mont=Image.new('RGB',(4*320,len(yaws)*250),'white');d=ImageDraw.Draw(mont)
for j,yaw in enumerate(yaws):
 names=[f'visible-{yaw}-{mode}'for mode in ['base135','clear135']];C=[frames[n+'-identifier']['camera']for n in names];assert C[0]==C[1]
 normal=[img(n+'-normal')for n in names];mask=[(img(n+'-identifier')==mid(n+'-identifier')).all(2)for n in names];Q=[np.ascontiguousarray(project(v,C[0]),'<f8')for v in V];vis=[witness(q,k)for q,k in zip(Q,mask)]
 for k in range(2):allvis[k].update(vis[k].tolist())
 common=np.intersect1d(*vis);union=np.union1d(*vis);de=B-A
 # crop around actual changed middle pixels, rather than a numerical-only maximum.
 delta=np.abs(normal[0].astype('i2')-normal[1].astype('i2'));diff=delta.max(2);yy,xx=np.where((diff>0)&(mask[0]|mask[1]));h,w=diff.shape
 if len(xx):
  x0=max(0,int(xx.min())-15);x1=min(w,int(xx.max())+16);y0=max(0,int(yy.min())-15);y1=min(h,int(yy.max())+16)
 else:x0,x1,y0,y1=0,w,0,h
 row=dict(yaw=yaw,baseVisible=counts(vis[0],A),candidateVisible=counts(vis[1],B),commonVisible=int(len(common)),commonImprovedOver1=int((de[common]<-1).sum()),commonWorsenedOver1=int((de[common]>1).sum()),candidateNewlyAbove20Visible=int(((B[vis[1]]>20)&(A[vis[1]]<=20)).sum()),candidateNewlyAbove30Visible=int(((B[vis[1]]>30)&(A[vis[1]]<=30)).sum()),changedMiddlePixels=int(len(xx)),strongMiddlePixels=int(((diff>8)&(mask[0]|mask[1])).sum()),crop=[x0,y0,x1,y1])
 rows.append(row);print(row,flush=True)
 for k in range(2):
  raw=Image.fromarray(normal[k]);overlay=raw.copy();dr=ImageDraw.Draw(overlay)
  for i in vis[k]:
   if [A,B][k][i]>20:
    p,q=Q[k][e[i]];dr.line([tuple(p[:2]),tuple(q[:2])],fill=(255,35,40)if [A,B][k][i]>45 else (255,160,15),width=2)
  for l,im in enumerate([raw,overlay]):
   im=im.crop((x0,y0,x1,y1));factor=min(320/im.width,220/im.height);im=im.resize((max(1,round(im.width*factor)),max(1,round(im.height*factor))),Image.Resampling.NEAREST);x=(2*k+l)*320;mont.paste(im,(x,j*250+23));d.text((x+4,j*250+4),f'{yaw} {["base",a.label][k]} {["native","overlay"][l]}',fill='black')
a0,a1=map(lambda x:np.array(sorted(x),int),allvis);common=np.intersect1d(a0,a1);q=dict(scope=__doc__,candidate=a.label,yaws=yaws,allFourViews=len(yaws)==4,rows=rows,uniqueBase=counts(a0,A),uniqueCandidate=counts(a1,B),commonImprovedOver1=int(((B-A)[common]<-1).sum()),commonWorsenedOver1=int(((B-A)[common]>1).sum()),newSharpVisible20=int(((B[a1]>20)&(A[a1]<=20)).sum()),newSharpVisible30=int(((B[a1]>30)&(A[a1]<=30)).sum()),releaseReady=False)
(O/'native-crease-comparison0630.json').write_text(json.dumps(q,indent=2));mont.save(O/'native-crease-crops0630.jpg',quality=95);print(q)
