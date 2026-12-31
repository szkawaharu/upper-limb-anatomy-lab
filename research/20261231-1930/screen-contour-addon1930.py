"""Projection objective on same-body actual reference silhouettes.
Exact source-conforming samples, area weighted. No obligation to match an
unvalidated stock anatomical shape; constrain only new external silhouette
excess beyond a one-pixel uncertainty margin. Actual WebKit still needed."""
from PIL import Image
from scipy.ndimage import distance_transform_edt,map_coordinates
class ScreenContour:
 def __init__(self):
  import zstandard as zs
  R0=Path('research/20261231-1930');r=json.load(open(R0/'actual-base-mask1930.json'));packed=(R0/'actual-base-mask1930.zst').read_bytes();assert H(packed)==r['packedSHA'];raw=zs.ZstdDecompressor().decompress(packed);assert H(raw)==r['rawSHA'] and len(r['rows'])==4
  Fp=np.fromfile(D/(seed+'-part')/'deltpost-faces.bin','<u4').reshape(-1,3);Xp=np.fromfile(D/(seed+'-part')/'deltpost-source-mm.bin','<f8').reshape(-1,3)
  rp=json.load(open(D/(seed+'-part')/'receipt.json'));assert H(Fp.tobytes())==rp['facesSHA'] and H(Xp.tobytes())==rp['sourceMmSHA']
  area=np.linalg.norm(np.cross(Xp[Fp[:,1]]-Xp[Fp[:,0]],Xp[Fp[:,2]]-Xp[Fp[:,0]]),axis=1)/2
  self.mass=np.bincount(Fp.ravel(),weights=np.repeat(area/3,3),minlength=len(Xp));self.mass*=1000./self.mass.sum()
  self.j,self.w=g.weights(Xp,lo,n,h);self.views=[]
  for f in r['rows']:
   assert f['angle']==135
   b=raw[f['offset']:f['offset']+f['bytes']];assert H(b)==f['packedSHA'];mask=np.unpackbits(np.frombuffer(b,'u1'),bitorder='little',count=f['height']*f['width']).reshape(f['height'],f['width']).astype(bool);assert H(mask.tobytes())==f['maskSHA']
   d=distance_transform_edt(~mask);gy,gx=np.gradient(d);c=f['camera'];yaw,pitch=c['yaw'],c['pitch'];z=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);z/=np.linalg.norm(z);u=np.cross([0,1,0],z);u/=np.linalg.norm(u);v=np.cross(z,u);scale=c['h']/c['zoom']*S
   self.views.append((f['yaw'],c,u,v,scale,np.asarray(c['target'])/S,d,gx,gy))
 def metric(self,Y,grad=False):
  P=np.einsum('ij,ijk->ik',self.w,Y[self.j]);rows=[];G=np.zeros_like(P);loss=0.
  for yaw,c,u,v,s,t,D0,gx,gy in self.views:
   rel=P-t;x=c['w']/2+rel@u*s-.5;y=c['h']/2-rel@v*s-.5
   assert x.min()>1 and x.max()<c['w']-2 and y.min()>1 and y.max()<c['h']-2,(yaw,x.min(),x.max(),y.min(),y.max())
   q=np.array([y,x]);d=map_coordinates(D0,q,order=1,mode='nearest',prefilter=False);ex=np.maximum(d-1.0,0)/s
   f=float(self.mass@(ex*ex));loss+=f
   rows.append({'yaw':yaw,'weightedRMSMm':float(np.sqrt(f/1000)),'maxBeyondMarginPixels':float(max(ex,default=0)*s),'outsideAreaFraction':float(self.mass[ex>0].sum()/1000),'loss':f})
   if grad:
    # exact gradient of bilinear sample in x/y (except integer knots).
    xi=np.floor(x).astype(int);yi=np.floor(y).astype(int);fx=x-xi;fy=y-yi
    dx=(1-fy)*(D0[yi,xi+1]-D0[yi,xi])+fy*(D0[yi+1,xi+1]-D0[yi+1,xi])
    dy=(1-fx)*(D0[yi+1,xi]-D0[yi,xi])+fx*(D0[yi+1,xi+1]-D0[yi,xi+1])
    G+=2*(self.mass*ex)[:,None]*(dx[:,None]*u-dy[:,None]*v)
  out={'loss':loss,'views':rows}
  return (out,scatter(self.j,self.w,G)) if grad else out
screen=ScreenContour()

class CoverageWitness:
 """Soft screen-position guide for actual newly exposed shoulder bone whose
 prior rendered layer is the posterior deltoid. Source points lie exactly
 on original material triangles. No depth target or requirement to cover."""
 def __init__(self):
  p=Path('../grid1930/visible-bone-witness1930.json');q=json.load(open(p))if p.exists()else json.load(gzip.open('research/20261231-1930/visible-bone-witness1930.json.gz','rt'));self.views=[]
  for yaw,c,u,v,s,t,*_ in screen.views:
   ww0=[r for r in q['witnesses']if r['yaw']==yaw]
   if not ww0:continue
   pts=np.array([r['sourcePointMm']for r in ww0]);j,w=g.weights(pts,lo,n,h)
   target=np.array([r['pixel']for r in ww0],float)+.5
   self.views.append((yaw,c,u,v,s,t,j,w,target))
 def metric(self,Y,grad=False):
  loss=0.;rows=[];GG=np.zeros_like(Y)
  for yaw,c,u,v,s,t,j,w,target in self.views:
   P=np.einsum('ij,ijk->ik',w,Y[j]);rel=P-t
   pix=np.c_[c['w']/2+rel@u*s,c['h']/2-rel@v*s]
   d=(pix-target)/s;ex=np.maximum(np.linalg.norm(d,axis=1)-1./s,0);f=float(500./len(P)*(ex@ex));loss+=f
   rows.append(dict(yaw=yaw,count=len(P),rmsPx=float(np.sqrt(np.mean(np.sum((pix-target)**2,axis=1)))),loss=f))
   if grad:
    g0=d/np.maximum(np.linalg.norm(d,axis=1)[:,None],1e-15);gg=(1000./len(P)*ex)[:,None]*(g0[:,0,None]*u-g0[:,1,None]*v);GG+=scatter(j,w,gg)
  q=dict(loss=loss,views=rows)
  return (q,GG)if grad else q
coverage=CoverageWitness()
