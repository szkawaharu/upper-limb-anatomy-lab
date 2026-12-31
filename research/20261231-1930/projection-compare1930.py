"""Actual-camera CPU front-layer projection for four-view high135 posterior
deltoid screening. Reuses checked upper/middle payload, stock 17 muscle rig
and three shoulder bones. Compare actual base and .25 reference first.
Proxy only; not rendering or physical-device acceptance."""
from pathlib import Path
import ctypes as ct,subprocess,sys,json,hashlib
import numpy as np
from PIL import Image,ImageDraw
from scipy.spatial.transform import Rotation
D=Path('../grid1400');R=Path('/tmp/stock-component1000');O=Path('../deltpost135-actual-verified1900');P=Path('../deltpost135-payload-verified1900');G=Path('../grid1930');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];rr=json.load(open(O/'receipt.json'));assert rr['complete'];m=json.load(open(P/'manifest.json'));ids={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']}
def rd(d,q,t):
 b=(d/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,t).reshape(-1,3)
def basis(c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);return x,np.cross(z,x),z
def project(V,c):
 x,y,z=basis(c);v=V-np.asarray(c['target']);return np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z]
so=Path('/tmp/fast-raster1930.so');subprocess.run(['g++','-std=c++17','-O3','-shared','-fPIC','-o',str(so),'research/20261231-1730/fast-raster1730.cpp'],check=True);lib=ct.CDLL(str(so));fptr=lib.raster;p=ct.c_void_p;fptr.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fptr.restype=None
def fast(V,F,roi,c):
 v=np.ascontiguousarray(project(V,c),dtype='<f8');f=np.ascontiguousarray(F,dtype='<u4');x0,y0,x1,y1=roi;d=np.empty((y1-y0,x1-x0),'<f8');i=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fptr(v.ctypes.data,f.ctypes.data,len(f),x0,y0,x1-x0,y1-y0,d.ctypes.data,i.ctypes.data,b.ctypes.data)
 return i,d,b
boneIds={'scapula':'FMA13395','humerus':'FMA23130','clavicle':'FMA13322'}
def read_bone(k):
 raw=(Path('/tmp/atlas0530')/(boneIds[k]+'.stl')).read_bytes();assert H(raw)==ids[boneIds[k]]['sha256'];n=int.from_bytes(raw[80:84],'little');assert len(raw)==84+50*n
 dtype=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(raw,dtype=dtype,offset=84,count=n)['v'].astype(float).reshape(-1,3);p=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];return p,np.arange(len(p)).reshape(-1,3)
def trans(v,b):return Rotation.from_quat(b['q']).apply(v-np.array(b['rest'])/S)+np.array(b['p'])/S
bone={k:read_bone(k)for k in boneIds}
def payload(kind,mode):
 q=next(x for x in m['rows']if x['kind']==kind and x['mode']==mode)
 out=[]
 for k,key,t in [('hi','highSHA','<f4'),('lo','lowSHA','<f4'),('f','facesSHA','<u4')]:
  b=(P/q[k]).read_bytes();assert H(b)==q[key];out.append(np.frombuffer(b,t).reshape(-1,3))
 v=out[0].astype(float)+out[1];assert H(v.astype('<f8').tobytes())==q['decodedSHA'];return v,out[2]
geom2={'v59TrapUpper':payload('v59TrapUpper','base'),'v59TrapMiddle':payload('v59TrapMiddle','base')}
cand={'screw':payload('v60DeltPost','screw'),'stockfit':payload('v60DeltPost','stockfit')}
for tag in sys.argv[1:]:
 p=D/(tag+'-part');r=json.load(open(p/'receipt.json'));assert r['ownerFloat32Exact']and r['edgeViolations']==r['areaViolations']==0
 v=np.fromfile(p/'deltpost-decoded.bin','<f8').reshape(-1,3);f=np.fromfile(p/'deltpost-faces.bin','<u4').reshape(-1,3);assert H(v.tobytes())==r['decodedSHA']and H(f.tobytes())==r['facesSHA'];cand[tag]=(v,f)
names=list(bone)+[x['id']for x in sr['source']];k='v60DeltPost';ki=names.index(k)
def beige(im):
 R,G,B=np.moveaxis(im[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
colors=np.array([[232,204,144],[239,232,176],[211,173,114]]+[[110,55,75]]*17,'u1');colors[3:]=[[231,103,90],[128,109,213],[125,204,190],[219,147,220],[120,156,221],[171,100,85],[224,87,149],[120,174,100],[203,110,48],[104,220,125],[124,158,84],[155,128,215],[220,180,190],[170,150,110],[180,125,180],[160,160,160],[180,125,140]][:17]
rows=[];views=[(315,0,(285,55,535,340),(110,265)),(270,3,(215,40,580,380),(100,280)),(45,6,(270,70,570,340),(110,265)),(0,9,(250,55,550,340),(90,270))]
M=Image.new('RGB',(300*(len(cand)+2),300*len(views)),'white');dr=ImageDraw.Draw(M)
for i,(yaw,ix,roi,yrange)in enumerate(views):
 f=rr['frames'][ix];assert (f['angle'],f['yaw'],f['mode'])==(135,yaw,'base');c=f['camera'];rg=f['bones'];pose=next(x for x in sr['poses']if x['angle']==135);assert pose['meta']['bones']==rg
 geom={k:(trans(v,rg[k])*S,ff)for k,(v,ff)in bone.items()}
 for x in sr['source']:geom[x['id']]=(rd(R,pose['files'][x['id']],'<f4'),rd(R/'reference',x['files']['faces'],'<u4'))
 geom.update(geom2);Z=np.stack([fast(*geom[k],roi,c)[1]for k in names]);x0,y0,x1,y1=roi
 A=np.array(Image.open(O/f'trap-compare-{ix}.png').convert('RGBA'));assert H(A[::-1].tobytes())==f['capture']['sha'];B=A[y0:y1,x0:x1];bg=A[0,-1,:3];real=np.any(B[:,:,:3]!=bg,axis=-1);realBeige=beige(B)
 ib=Z.argmax(0);vb=np.isfinite(Z.max(0));bb=(ib<3)&vb
 def e(valid):return max(max(np.flatnonzero(valid[j]),default=-1)+x0 for j in range(yrange[0]-y0,yrange[1]-y0))
 im=Image.fromarray(B[:,:,:3]);im.thumbnail((300,280));M.paste(im,(0,i*300+20));dr.text((4,i*300+4),f'{yaw} actual base',fill='black')
 for j,(tag,g)in enumerate([('base',geom[k]),*cand.items()]):
  Q=Z.copy();Q[ki]=fast(*g,roi,c)[1];ind=Q.argmax(0);valid=np.isfinite(Q.max(0));bone0=(ind<3)&valid
  row=dict(yaw=yaw,mode=tag,tipX=int(e(valid)),realBaseTip=int(e(real)),newBody=int((valid&~vb).sum()),removedBody=int((vb&~valid).sum()),boneProxy=int(bone0.sum()),newBone=int((bone0&~bb).sum()),removedBone=int((bb&~bone0).sum()),actualBaseForegroundOverlap=int((vb&real).sum()),actualBaseForeground=int(real.sum()),actualBaseBeige=int(realBeige.sum()));rows.append(row);print(row,flush=True)
  img=np.full(ind.shape+(3,),[17,25,38],'u1');img[valid]=colors[ind[valid]];im=Image.fromarray(img);im.thumbnail((295,280));M.paste(im,((j+1)*300,i*300+20));dr.text(((j+1)*300+4,i*300+4),f'{yaw} {tag[-24:]}',fill='black')
M.save(G/'projection-compare1930.jpg',quality=90);(G/'projection-compare1930.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
