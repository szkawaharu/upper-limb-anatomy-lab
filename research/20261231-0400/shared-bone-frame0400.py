"""Shared scapular deformation with ALL source scapula and vertebra
surface vertices in analytically rigid regions, in addition to exact
source muscle owner endpoints. Common ambient divergence-free map, so
ideal continuum contact to these bones and between four muscles is
preserved. Discrete source triangles and other bones still independent.
No source mesh or attachment metadata modified."""
from pathlib import Path
import numpy as np,json,re,hashlib,vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial import ConvexHull
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
D=Path('work0330');R=Path('/tmp/stock-trap0330');O=Path('work0400/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1);rig=json.load(open(D/'payload/trap-compare-manifest.json'))['rig'];keys=('v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator');xs=[];ws=[];fs=[];es=[];les=[];ars=[];regions=[];beg=0
for k in keys:
 X=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');F=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);ar=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));xs.append(X);ws.append(w);fs.append(F);es.append(E);les.append(le);ars.append(ar);regions.append(slice(beg,beg+len(X)));beg+=len(X)
X=np.concatenate(xs);w=np.concatenate(ws);B0=X[w==0];P0=X[w==1];c0=P0.mean(0);freeC=X[(w>0)&(w<1)].mean(0)
html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={x['id']:x for x in atlas['verified']}
def bone(fn):
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ids[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();v=vtk_to_numpy(r.GetOutput().GetPoints().GetData()).astype(float);return np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S]
scap=bone('FMA13395.stl');vertebra=np.concatenate([bone(q['file'])for q in man if re.match(r'^[CT]\d+$',q['id'])]);B=np.concatenate([B0,vertebra]);P=np.concatenate([P0,scap]);Bh=B[ConvexHull(B).vertices];Ph=P[ConvexHull(P).vertices];print('fixed',len(B),len(Bh),'moving',len(P),len(Ph),flush=True)
def quint(z):return z*z*z*(10-15*z+6*z*z)
def geom(a):
 b=rig[str(a)]['scapula'];rot=Rotation.from_quat(b['q']);c1=rot.apply(c0-np.array(b['rest'])/S)+np.array(b['p'])/S;om=rot.as_rotvec();d=c1-c0
 return om,d
def run(a,axis,gamma,mode,steps=24,profile='quintic'):
 om,d=geom(a);s0=float((Bh@axis).max()+.1)
 # Entire full source bone triangulation in the rigid region; support hull exact
 # linear projections sufficient. Fixed trunk and owner coordinates verified.
 def par(t):
  R=Rotation.from_rotvec(t*om);center=c0+t*d;pt=R.apply(Ph-c0)+center;s1=float((pt@axis).min()-.1)
  if s1-s0<2:raise ValueError('gap')
  g=center+gamma*R.apply(freeC-c0);return center,s1,g
 params=[par(i/(2*steps))for i in range(2*steps+1)]
 def vel(Y,p):
  center,s1,g=p;r=Y-center;rr=Y-g;z=np.clip((Y@axis-s0)/(s1-s0),0,1)
  if profile=='quintic':ww=quint(z);dw=30*z*z*(1-z)*(1-z)/(s1-s0)
  else:
   ep=.18;total=1-ep;l=z<ep;h=z>1-ep;ww=(z-ep*.5)/total;dw=np.full(len(z),1/total);u=z[l]/ep;ww[l]=ep*(u**3-.5*u**4)/total;dw[l]=(3*u*u-2*u**3)/total;u=(1-z[h])/ep;ww[h]=1-ep*(u**3-.5*u**4)/total;dw[h]=(3*u*u-2*u**3)/total;dw/=s1-s0
  rt=rr-(rr@axis)[:,None]*axis;k=np.cross(axis,om);bb=float(axis@(d+np.cross(om,g-center)));kr=rt@k;L=np.sum(rt*rt,1);grad=bb*.5*rt+(L[:,None]*k+2*kr[:,None]*rt)/8
  if mode=='poisson':return ww[:,None]*(d+np.cross(om,r))-dw[:,None]*grad
  pot=.5*np.cross(d+np.cross(om,g-center),rr)-.5*np.sum(rr*rr,1)[:,None]*om
  return ww[:,None]*(d+np.cross(om,r))+np.cross(dw[:,None]*axis,pot)
 Y=X.copy();dt=1/steps
 for i in range(steps):
  p,q,r=params[2*i:2*i+3];k1=vel(Y,p);k2=vel(Y+.5*dt*k1,q);k3=vel(Y+.5*dt*k2,q);k4=vel(Y+dt*k3,r);Y+=dt*(k1+2*k2+2*k3+k4)/6
 return Y,float(min(p[1]-s0 for p in params)),s0
rows=[]
for a in (30,60,90):
 om,d=geom(a)
 # Max-margin fixed separating axis across entire artificial rigid path:
 # Lipschitz reserve handles between samples, using hull radius.
 trail=np.concatenate([Rotation.from_rotvec(t*om).apply(Ph-c0)+c0+t*d for t in np.linspace(0,1,65)]);T=trail[ConvexHull(trail).vertices];reserve=(N(om)*N(Ph-c0).max()+N(d))/128
 def gap(v):v=v/N(v);return float((T@v).min()-(Bh@v).max()-reserve)
 u=np.array([1.,0,0]);opt=minimize(lambda v:-gap(v),u,method='Powell',options={'maxiter':100});axis=opt.x/N(opt.x);print('GAP',a,gap(u),gap(axis),axis,flush=True)
 for name,ax in [('x',u),('best',axis)]:
  if gap(ax)<=2:continue
  for gm in (.0,.5,1.):
   for mode,prof in [('poisson','quintic'),('poisson','flat'),('curl','flat')]:
    tag=f'rigidbones-{name}-{gm:g}-{mode}-{prof}'
    try:Y,ww,s0=run(a,ax,gm,mode,profile=prof)
    except ValueError:continue
    PP=(Y*S).astype('<f4');out=[]
    for i,(k,s) in enumerate(zip(keys,regions)):
     V=PP[s].copy();Q=np.fromfile(R/f'{k}-{a}.f32','<f4').reshape(-1,3);pin=(ws[i]==0)|(ws[i]==1);er0=N(V[pin].astype(float)-Q[pin].astype(float))/S;assert er0.max(initial=0)<.001;V[pin]=Q[pin];Pmm=V.astype(float)/S;E=es[i];F=fs[i];er=N(Pmm[E[:,1]]-Pmm[E[:,0]])/les[i];ar=N(np.cross(Pmm[F[:,1]]-Pmm[F[:,0]],Pmm[F[:,2]]-Pmm[F[:,0]]))/ars[i];r={'muscle':k,'edgeBad':int(((er<.5)|(er>2)).sum()),'areaBad':int(((ar<.5)|(ar>2)).sum()),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'pinErrorMm':float(er0.max(initial=0)),'sha':H(V.tobytes())};out.append(r);V.tofile(O/f'{k}-{tag}-{a}.f32')
    row={'angle':a,'tag':tag,'axis':ax.tolist(),'gamma':gm,'mode':mode,'profile':prof,'minTransitionMm':ww,'continuousPlaneReserveMm':reserve,'globalPathGapMm':gap(ax),'fixedBoneVertices':len(vertebra),'movingBoneVertices':len(scap),'rows':out};rows.append(row);print(a,tag,[(q['muscle'],q['edgeBad'],q['areaBad'])for q in out],flush=True);(O/'shared-bone-frame0400.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
