"""Detect actual-visible chart-induced middle-trapezius creases:
two adjacent child faces sharing one original planar material triangle.
Compare posed dihedral to source, and verify edge projection in the
native actual middle-trap ID mask with CPU depth. No inference about
natural source triangle edges or real clinical anatomy."""
from pathlib import Path
import json,hashlib,ctypes as ct,sys,numpy as np
from PIL import Image,ImageDraw
S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();P=Path('/tmp/lab0600/h3-actual');D=Path('../grid1400');G=Path('../grid0600');base='middle-shoulder-gap-b0130-hybrid'
r=json.load(open(P/'receipt.json'));names=list(r['legend']);pal=np.array([r['legend'][k]for k in names],'u4');codes=(pal[:,0]<<16)|(pal[:,1]<<8)|pal[:,2];lut=np.full(1<<24,-1,'i2');lut[codes]=np.arange(len(names),dtype='i2');mid=names.index('muscle:right:v59TrapMiddle');frames={x['name']:x for x in r['frames']}
def part(tag):
 p=D/(tag+'-part');q=json.load(open(p/'receipt.json'))
 def rd(fn,t,h,d=3):
  b=(p/f'middle-{fn}.bin').read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,d)
 return rd('source-mm','<f8','sourceMmSHA'),rd('decoded','<f8','decodedSHA')/S,rd('faces','<u4','facesSHA'),rd('parents','<u4','parentSHA',1).ravel()
X,V,F,pa=part(base)
a=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);f=np.repeat(np.arange(len(F)),3);order=np.lexsort((a[:,1],a[:,0]));e=a[order];f=f[order];assert np.array_equal(e[::2],e[1::2]);edges=e[::2];adj=f.reshape(-1,2);same=pa[adj[:,0]]==pa[adj[:,1]];edges=edges[same];adj=adj[same]
def angle(V):
 A=V[F];n=np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]);n/=np.linalg.norm(n,axis=1)[:,None];return np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',n[adj[:,0]],n[adj[:,1]]),-1,1)))
srcA=angle(X);A=angle(V);assert srcA.max()<1e-4
sel=np.flatnonzero(A>20);print('internal same-parent edges',len(edges),'source max angle',srcA.max(),'posed>20',len(sel),'max',A.max())
lib=ct.CDLL('/tmp/fast-raster0600.so');fptr=lib.raster;p=ct.c_void_p;fptr.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fptr.restype=None
def project(V,c):
 yaw,p=c['yaw'],c['pitch'];z=np.array([np.sin(yaw)*np.cos(p),np.sin(p),np.cos(yaw)*np.cos(p)]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V*S-np.asarray(c['target']);return np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z]
visible=set();rows=[];mont=Image.new('RGB',(740,4*330),'white');dr=ImageDraw.Draw(mont)
for i,yaw in enumerate([45,90,315,0]):
 name=f'visible-{yaw}-base135-identifier';f0=frames[name];c=f0['camera'];im=np.asarray(Image.open(P/(name+'.png')).convert('RGBA'));assert H(im[::-1].tobytes())==f0['capture']['sha'];C=im[:,:,:3].astype('u4');mask=lut[(C[:,:,0]<<16)|(C[:,:,1]<<8)|C[:,:,2]]==mid
 normal=np.asarray(Image.open(P/(f'visible-{yaw}-base135-normal.png')).convert('RGBA'));assert H(normal[::-1].tobytes())==frames[f'visible-{yaw}-base135-normal']['capture']['sha']
 Q=np.ascontiguousarray(project(V,c),'<f8');w,h=c['w'],c['h'];d=np.empty((h,w),'<f8');fi=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fptr(Q.ctypes.data,F.ctypes.data,len(F),0,0,w,h,d.ctypes.data,fi.ctypes.data,b.ctypes.data)
 screen=Q[edges[sel]];valid=np.zeros(len(sel),bool)
 # Only exact native-ID pixels and CPU front depth corresponding to one
 # of the two neighboring triangles, to avoid claiming hidden creases.
 for t in [.2,.5,.8]:
  a=screen[:,0]*(1-t)+screen[:,1]*t;xx=np.floor(a[:,0]).astype(int);yy=np.floor(a[:,1]).astype(int)
  for dy in [-1,0,1]:
   for dx in [-1,0,1]:
    u=xx+dx;v=yy+dy;ii=np.flatnonzero((u>=0)&(u<w)&(v>=0)&(v<h))
    face=fi[v[ii],u[ii]];ok=mask[v[ii],u[ii]]&((face==adj[sel[ii],0])|(face==adj[sel[ii],1]))&(abs(d[v[ii],u[ii]]-a[ii,2])<.0015)
    valid[ii[ok]]=True
 which=sel[valid];visible.update(which.tolist());q=dict(yaw=yaw,visibleEdges=len(which),angleOver30=int((A[which]>30).sum()),angleOver45=int((A[which]>45).sum()),angleOver60=int((A[which]>60).sum()),maxAngle=float(A[which].max(initial=0)));rows.append(q);print(q)
 over=Image.fromarray(normal[:,:,:3]);draw=ImageDraw.Draw(over)
 for e in which:
  a,b=Q[edges[e]];draw.line([tuple(a[:2]),tuple(b[:2])], fill=(255,160,15)if A[e]<45 else (255,30,45),width=2)
 for j,p0 in enumerate([Image.fromarray(normal[:,:,:3]),over]):
  p0.thumbnail((370,310));mont.paste(p0,(j*370,i*330+20));dr.text((j*370+4,i*330+5),f'{yaw} '+('actual'if j==0 else 'visible chart crease'),fill='black')
vis=np.asarray(sorted(visible),int);q=dict(scope=__doc__,sourcePlanarEdges=len(edges),sourceDihedralMaxDeg=float(srcA.max()),allPosedEdgesOver20=len(sel),visibleUnique=len(vis),views=rows,candidates=[],releaseReady=False)
print('visible unique',len(vis))
witness=[dict(edge=edges[i].tolist(),adjacentFaces=adj[i].tolist(),sourceParent=int(pa[adj[i,0]]),dihedralDeg=float(A[i]),sourceMidMm=X[edges[i]].mean(0).tolist(),posedMidMm=V[edges[i]].mean(0).tolist())for i in vis]
for tag in sys.argv[1:]:
 x,v,f,p=part(tag);assert np.array_equal(x,X)and np.array_equal(f,F)and np.array_equal(p,pa);B=angle(v);delta=B[vis]-A[vis];q['candidates'].append(dict(tag=tag,visibleWorseOver1=int((delta>1).sum()),visibleImprovedOver1=int((delta< -1).sum()),maxWorse=float(delta.max(initial=0)),maxImproved=float((-delta).max(initial=0))))
(G/'middle-visible-crease0600.json').write_text(json.dumps(q,indent=2));(G/'middle-visible-crease-witness0600.json').write_text(json.dumps(witness,indent=2));mont.save(G/'middle-visible-crease0600.jpg',quality=90)
