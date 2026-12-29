"""Volume-neutral coherent layer direction screening across source sheets. Avoid
inconsistent per-triangle push directions. Search broad geodesic support
and taper at all fixed pins/seams. Shape/bone/contact not adopted here."""
import numpy as np,json,gzip,hashlib,itertools
from pathlib import Path
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
N=lambda x:np.linalg.norm(x,axis=-1);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
R=Path('research');D=Path('../results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').reshape(-1,3);idx=read('sourceIndex');pins=idx[read('pins')];labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));fixed=set(pins.tolist())
for lab,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(lab))[np.array(ids,int)].tolist())
fixed=np.asarray(sorted(fixed),int);S0=Path('/tmp/stock-native0700');r=json.load(open(S0/'receipt.json'));src=next(x for x in r['source']if x['id']=='v58Serratus')
def sr(k,dtype):
 f=src['files'][k];b=(S0/'reference'/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
Y=sr('rest','<f4').astype(float)/S;G=sr('faces','<u4');a=next(x for x in r['poses']if x['angle']==87)['files']['v58Serratus'];v=(S0/a['name']).read_bytes();assert H(v)==a['sha'];Q=np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/S;L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3).astype(float)/S
z=np.load(D/'lat-contact-rest-aligned0700.npz');pairs=z['pairs'];fi=F[pairs[:,0]];gj=G[pairs[:,1]];c=L[fi];d=Q[gj];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Le=N(X[E[:,1]]-X[E[:,0]]);Ae=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));f0,f1=E.T;graph=coo_matrix((np.r_[Le,Le],(np.r_[f0,f1],np.r_[f1,f0])),shape=(len(X),len(X))).tocsr()
fixedDist=dijkstra(graph,indices=fixed,directed=False,min_only=True)
def sm(t):t=np.clip(t,0,1);return t*t*(3-2*t)
def norms(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);v=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],1);ln=N(v);return v/np.maximum(ln[:,:,None],1e-30),ln
ax,ln=norms(c,d);pa=np.einsum('nvi,nki->nkv',c,ax);pb=np.einsum('nvi,nki->nkv',d,ax);bmin=pb.min(2);bmax=pb.max(2)
# Keep directions outward/lateral-posterior, moderate vertical component,
# and supplement with source-oriented axes aggregation.
sheets=[0,7,9];options={};masks={}
# Gradient for signed volume in each closed source component. With all
# vertices moving parallel to a single vector u times scalar mask w, all
# second/third determinant terms vanish; volume is exactly affine in
# u. Constrain dot(sum_i w_i * gradV_i,u)=0 (before F32 rounding).
vgrad={}
for k in sheets:
 f=F[(labels[F]==k).all(1)];t=L[f]-L[np.flatnonzero(labels==k)].mean(0);g=np.zeros_like(L)
 for j in range(3):np.add.at(g,f[:,j],np.cross(t[:,(j+1)%3],t[:,(j+2)%3])/6)
 vgrad[k]=g

for sheet in sheets:
 sel=labels[fi[:,0]]==sheet;ids=np.unique(fi[sel]);dist=dijkstra(graph,indices=ids,directed=False,min_only=True);base=z['axes'][sel];mean=base.mean(0);mean/=N(mean)
 dirs=[]
 for deg in range(-30,121,15):
  for elev in [-.35,0,.35]:
   v=np.array([np.cos(np.deg2rad(deg)),elev,np.sin(np.deg2rad(deg))]);dirs.append(v/N(v))
 dirs.append(mean)
 records=[]
 for radius in [12,20,30]:
  for taper in [5,10]:
   w=sm(1-dist/radius)*sm(fixedDist/taper);w[labels!=sheet]=0;w[fixed]=0
   if not np.isfinite(w).all():w[~np.isfinite(w)]=0
   masks[sheet,radius,taper]=w
   ww=w[fi[sel]];vg=np.sum(vgrad[sheet]*w[:,None],axis=0);ln0=N(vg);assert ln0>1e-9;g=vg/ln0
   # Project outward/anatomically oriented trial direction to volume-neutral
   # plane. Include full plane sampling with outward compatibility.
   dn=[]
   for vec in dirs:
    vr=vec-(vec@g)*g
    if N(vr)>1e-8:
     vr/=N(vr)
     if vr[0]>=-.1 and vr[2]>=-.2:dn.append(vr)
   v=np.eye(3)[np.argmin(np.abs(g))];u=np.cross(g,v);u/=N(u);v=np.cross(g,u)
   for theta in np.arange(0,360,15):
    q=u*np.cos(np.deg2rad(theta))+v*np.sin(np.deg2rad(theta))
    if q[0]>=-.1 and q[2]>=-.2:dn.append(q)
   for vec in dn:
    pr=np.einsum('nki,i->nk',ax[sel],vec)
    for amp in [.5,1.,2.,3.,4.,6.,8.]:
     ap=pa[sel]+amp*pr[:,:,None]*ww[:,None,:];g=np.maximum(ap.min(2)-bmax[sel],bmin[sel]-ap.max(2));g[ln[sel]<1e-10]=-np.inf;sep=(g.max(1)>.01);records.append({'volumeGradientDot':float(vg@vec),'sheet':sheet,'radius':radius,'taper':taper,'direction':vec.tolist(),'amp':amp,'certifiedWitnessCleared':int(sep.sum()),'totalWitness':int(sel.sum()),'medianGapMm':float(np.median(g.max(1)))})
 # rank separation and choose Pareto across amplitude; shape will determine.
 records.sort(key=lambda x:(-x['certifiedWitnessCleared'],x['amp'],-x['taper'],-x['radius']))
 options[sheet]=records
 print('sheet',sheet,'best',records[:3],flush=True)
# Build coherent combined trials selecting best within amplitude and radius 
# with enough taper; common source shape and no pin displacement.
V0={}
for k in [0,7,8,9]:
 f=F[(labels[F]==k).all(1)];cc=X[np.flatnonzero(labels==k)].mean(0);q=X[f]-cc;V0[k]=(f,cc,float(np.einsum('ij,ij->i',q[:,0],np.cross(q[:,1],q[:,2])).sum()/6))
be=N(L[E[:,1]]-L[E[:,0]])/Le;ba=N(np.cross(L[F[:,1]]-L[F[:,0]],L[F[:,2]]-L[F[:,0]]))/Ae;bad=lambda a:(a<.5)|(a>2)
rows=[]
for maxamp in [1.,2.,3.,4.,6.,8.]:
 for taper in [5,10]:
  v=L.copy();picked=[]
  for s in sheets:
   x=next(r for r in options[s]if r['amp']<=maxamp and r['taper']==taper);w=masks[s,x['radius'],taper];v+=w[:,None]*x['amp']*np.asarray(x['direction']);picked.append(x)
  raw=(v*S).astype('<f4');assert np.array_equal(raw[fixed],(L[fixed]*S).astype('<f4'));v=raw.astype(float)/S;er=N(v[E[:,1]]-v[E[:,0]])/Le;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/Ae
  vol={};I=np.flatnonzero((raw!=(L*S).astype('<f4')).any(1))
  for k,(f,cc,v0)in V0.items():
   a=v[f]-cc;vol[k]=float(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6/v0)
  fn=f'lat-neutral-amp{maxamp:g}-t{taper}0700.npz';np.savez_compressed(D/fn,index=I.astype('<u4'),position=raw[I]);row={'maxamp':maxamp,'taper':taper,'predictedWitnessCleared':sum(x['certifiedWitnessCleared']for x in picked),'newEdgeBad':int(bad(er).sum()),'newFaceBad':int(bad(ar).sum()),'volumes':vol,'support':len(I),'maxMoveMm':float(N(v-L).max()),'picked':picked,'file':fn,'sha':H((D/fn).read_bytes())};rows.append(row);print({k:v for k,v in row.items()if k!='picked'},flush=True)
out={'scope':__doc__,'perSheetBest':{k:v[:10]for k,v in options.items()},'trials':rows,'releaseReady':False};(D/'lat-neutral-direction0700.json').write_text(json.dumps(out,indent=2))
