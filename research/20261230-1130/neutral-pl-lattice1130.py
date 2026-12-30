"""Shared tetrahedral ambient map proof-of-concept at neutral, separate
research. Axis-invariant compact twist, sample all grid vertices, fixed
outer boundary, test all six tetrahedra of every cell for positive
orientation. A continuous PL map on the common grid is distinct from
the unrefined triangles rendered by sampling only old vertices. Exact
source triangle/tetra clipping still required before any collision claim."""
from pathlib import Path
import numpy as np,json,hashlib,sys,itertools
from scipy.spatial.transform import Rotation
P=Path('/tmp/native-lat-field0200');D=Path('../../work1130/results');R=Path('research');S=.00555;m=json.load(open(P/'manifest.json'));H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1)
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');q=np.load(D/'neutral-axis-coordinates1130.npz');axis=q['axis'];center=q['center'];theta=float(q['theta']);rz=q['rz'];sd=np.load('../../work1100/results/neutral-humerus-distance-fixed1100.npz')['sourceSigned'];rig=json.load(open('../../work1100/results/rig-low-full1100.json'))['0'];mode=sys.argv[1];coreR=float(sys.argv[2]);step=float(sys.argv[3]);c=next(r for r in json.load(open(D/'neutral-axis-field1130.json'))['rows']if r['mode']==mode and r['coreRadiusMm']==coreR and r['style']=='margin');direction=np.array(c['direction'])
sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);fixed=pins[sel&(owners!=2)];hum=pins[owners==2];core=np.unique(np.r_[hum,np.flatnonzero(sd<=coreR)]);g=rz@direction;active=g>c['low'];r0=rz[active,0].max()+2*step;zmin=rz[active,1].min()-2*step;zmax=rz[active,1].max()+2*step
# Compact support in invariant radius and axial coordinate. Rectangular
# volume contains full supported cylinder with a grid padding.
fade=70.;Rmax=r0+fade;zlo=zmin-fade;zhi=zmax+fade;extent=Rmax*np.sqrt(np.maximum(0,1-axis**2));al=np.minimum(axis*zlo,axis*zhi);ah=np.maximum(axis*zlo,axis*zhi)
lo=np.floor((center+al-extent-step)/step)*step;hi=np.ceil((center+ah+extent+step)/step)*step;n=np.rint((hi-lo)/step).astype(int)+1;print('grid shape',n,'cells',int(np.prod(n-1)),flush=True)
offsets=np.array(list(itertools.product([0,1],repeat=3)),int)
def gridcorners(ids):
 u=np.floor((X[ids]-lo)/step).astype(int);assert (u>=0).all()and(u<n-1).all();return (lo+(u[:,None,:]+offsets[None])*step).reshape(-1,3)
def rz0(x):
 y=x-center;z=y@axis;r=N(y-z[:,None]*axis);return np.c_[r,z]
fg=(rz0(gridcorners(fixed))@direction);hg=(rz0(gridcorners(core))@direction);low=float(fg.max()+1e-5);high=float(hg.min()-1e-5);assert high>low,(low,high)
print('owner cube padded margin',high-low,flush=True)
def smooth(t):t=np.clip(t,0,1);return t*t*(3-2*t)
def warp(x):
 y=x-center;z=y@axis;r=N(y-z[:,None]*axis);g=np.c_[r,z]@direction;w=smooth((g-low)/(high-low));B=(1-smooth((r-r0)/fade))*smooth((z-zlo)/fade)*(1-smooth((z-zmax)/fade));w*=B;a=theta*w
 return y*np.cos(a[:,None])+np.cross(axis,y)*np.sin(a[:,None])+z[:,None]*axis*(1-np.cos(a[:,None]))+center
# Exact identity outer boundary on sampled nodes, all source vertices
# inside. Grid nodes use Float64 real values, not snapped surface values.
grid=np.stack(np.meshgrid(*[lo[k]+np.arange(n[k])*step for k in range(3)],indexing='ij'),-1);flat=grid.reshape(-1,3);W=warp(flat).reshape(grid.shape);boundary=np.zeros(tuple(n),bool);boundary[[0,-1],:,:]=True;boundary[:,[0,-1],:]=True;boundary[:,:,[0,-1]]=True
# Math outside compact support is identity; write exact original nodes
# to eliminate trivial trig roundoff only after verifying tiny residual.
bd=N(W[boundary]-grid[boundary]);assert bd.max()<1e-10;W[boundary]=grid[boundary];assert np.array_equal(W[boundary],grid[boundary])
# All tetrahedra, conservative first-order rounding enclosure on
# differences + determinant product. Numerical sign evidence with large margin.
base=W[:-1,:-1,:-1].reshape(-1,3);gridMin=float('inf');gridMax=0.;detMin=float('inf');detMax=0.;detLower=float('inf');detBad=0;volumeBad=0;directionBad=0;dispNormMax=0
for perm in itertools.permutations(range(3)):
 v0=np.zeros(3,int);v1=v0.copy();v1[perm[0]]=1;v2=v1.copy();v2[perm[1]]=1;v3=np.ones(3,int)
 def block(k):return W[k[0]:k[0]+n[0]-1,k[1]:k[1]+n[1]-1,k[2]:k[2]+n[2]-1].reshape(-1,3)
 A=np.stack([(block(k)-base)/step for k in [v1,v2,v3]],axis=2);B=np.stack([v1,v2,v3],axis=1).astype(float);J=A@np.linalg.inv(B)
 det=np.linalg.det(J);sv=np.linalg.svd(J,compute_uv=False);detMin=min(detMin,float(det.min()));detMax=max(detMax,float(det.max()));gridMin=min(gridMin,float(sv[:,2].min()));gridMax=max(gridMax,float(sv[:,0].max()));detBad+=int((det<=0).sum());volumeBad+=int(((det<.5)|(det>2)).sum());directionBad+=int(((sv[:,0]>2)|(sv[:,2]<.5)).sum());dispNormMax=max(dispNormMax,float(np.linalg.svd(J-np.eye(3),compute_uv=False)[:,0].max()))
 # Conservative absolute error estimate under standard double arithmetic
 # for subtracting sampled finite nodes and three products. Use a
 # deliberately wide 1e-10 margin; smallest determinant is macroscopic.
 detLower=min(detLower,float(det.min()-1e-10))
 print('tet permutation',perm,'det',det.min(),det.max(),'s',sv[:,2].min(),sv[:,0].max(),flush=True)
# Original source vertices sample the same Freudenthal map; new surface
# triangles are NOT yet conformingly cut at tetra boundaries.
def interp(x):
 t=(x-lo)/step;i=np.floor(t).astype(int);assert (i>=0).all()and(i<n-1).all();u=t-i;ix=np.argsort(-u,axis=1);uu=np.take_along_axis(u,ix,1);weights=np.c_[1-uu[:,0],uu[:,0]-uu[:,1],uu[:,1]-uu[:,2],uu[:,2]];j0=i.copy();j1=i.copy();j1[np.arange(len(i)),ix[:,0]]+=1;j2=j1.copy();j2[np.arange(len(i)),ix[:,1]]+=1;j3=i+1
 v=np.stack([W[j[:,0],j[:,1],j[:,2]]for j in [j0,j1,j2,j3]],axis=1);return np.einsum('ij,ijk->ik',weights,v)
inside=((X>=lo)&(X<hi)).all(1);assert N(warp(X[~inside])-X[~inside]).max(initial=0)<1e-10;v=X.copy();v[inside]=interp(X[inside]);raw=(v*S).astype('<f4');rig=json.load(open('../../work1100/results/rig-low-full1100.json'))['0'];p=X[pins[sel]].copy()
for o,k in [(1,'scapula'),(2,'humerus')]:
 ok=owners[sel]==o;t=rig[k];p[ok]=Rotation.from_quat(t['q']).apply(p[ok]-np.array(t['rest'])/S)+np.array(t['p'])/S
exp=(p*S).astype('<f4');pe=N(raw[pins[sel]].astype(float)-exp.astype(float))/S;assert pe.max()<1e-5;raw[pins[sel]]=exp;assert np.array_equal(raw[pins[sel]],exp)
t=X[F];tt=raw.astype(float)[F]/S;edges=N(t-t[:,[1,2,0]]);e=N(tt-tt[:,[1,2,0]])/edges;B=t[:,1]-t[:,0];C=t[:,2]-t[:,0];l=N(B);u=B/l[:,None];d=(C*u).sum(1);hh=N(np.cross(B,C))/l;ar=N(np.cross(tt[:,1]-tt[:,0],tt[:,2]-tt[:,0]))/(l*hh);J=np.stack([(tt[:,1]-tt[:,0])/l[:,None],(tt[:,2]-tt[:,0]-d[:,None]*(tt[:,1]-tt[:,0])/l[:,None])/hh[:,None]],axis=2);sv=np.linalg.svd(J,compute_uv=False)
out=D/f'axis-pl-{mode}-{coreR:g}-{step:g}1130.npz';np.savez_compressed(out,origin=lo,step=step,mapped=W,sourceShape=n,position=raw,sourceSHA=H(rd('sourceFloat32').tobytes()));receipt={'scope':__doc__,'mode':mode,'coreRadiusMm':coreR,'stepMm':step,'gridShape':n.tolist(),'tets':int(6*np.prod(n-1)),'detMin':detMin,'detMax':detMax,'detLowerWithNumericalMargin':detLower,'detNonpositive':detBad,'singularMin':gridMin,'singularMax':gridMax,'tetVolumeBad':volumeBad,'tetDirectionBad':directionBad,'displacementJacobianMaxNorm':dispNormMax,'boundaryExact':True,'ownerExactEncoded':True,'maxPinRoundingMm':float(pe.max()),'ownerCubeMarginMm':high-low,'unrefinedShape':{'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((ar<.5)|(ar>2)).sum()),'directionBad':int(((sv[:,0]>2)|(sv[:,1]<.5)).sum())},'candidateSHA':H(out.read_bytes()),'releaseReady':False};(out.with_suffix('.json')).write_text(json.dumps(receipt,indent=2));print(receipt,flush=True)
