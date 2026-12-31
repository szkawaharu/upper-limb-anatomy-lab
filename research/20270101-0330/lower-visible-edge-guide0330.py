"""Replay actual WebKit diagnostic ID changes and stock triangle rays.
Map affected stock triangles to immutable exact source parent faces and
generate a SMALL soft shape objective only. No owner reassignments, no
claim the stock shape or hiding naturally exposed bone is correct. Use
strict material and geometric contact guards before any new rendering."""
from pathlib import Path
import json,numpy as np,hashlib,sys
from PIL import Image
from collections import Counter
G=Path('../grid0330');P=Path('../grid0300/lower-broad-actual-ci');S=.00555;D=Path('../grid1400');R=Path('/tmp/stock-broad0300');raw=Path('../grid0200/lower-raw');k='v59TrapLower';H=lambda b:hashlib.sha256(b).hexdigest();a=int(sys.argv[1]) if len(sys.argv)>1 else 171;seed=sys.argv[2]if len(sys.argv)>2 else 'lower-scapula-gap-a0200';z=np.load(D/(seed+'.npz'));h=z['step'];hi=z['lo']+h*(z['n']-1)
rr=json.load(open(R/'receipt.json'));s=next(x for x in rr['source']if x['id']==k);p=next(x for x in rr['poses']if x['angle']==a)
def rd(f,root,t):b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,t).reshape(-1,3)
V=rd(p['files'][k],R,'<f4').astype(float);SV=rd(s['files']['rest'],R/'reference','<f4').astype(float);F=rd(s['files']['faces'],R/'reference','<u4');X=np.fromfile(raw/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);A=np.c_[-(X[:,0]+14),1.7/S+X[:,2]-1341,X[:,1]+72+.08/S];F0=np.fromfile(raw/(k+'-faces.bin'),'<u4').reshape(-1,3);vp=np.fromfile(raw/(k+'-parent.bin'),'<u4');fp=np.fromfile(raw/(k+'-faceP.bin'),'<i4');assert len(fp)==len(F0) and len(vp)==len(X);r=json.load(open(P/'receipt.json'));legend=r['legend'];names=list(legend);rgb=np.array([legend[x]for x in names],'u4');codes=(rgb[:,0]<<16)|(rgb[:,1]<<8)|rgb[:,2];lut=np.full(1<<24,-1,'i2');lut[codes]=np.arange(len(names),dtype='i2');ix={v:i for i,v in enumerate(names)};lower=ix['muscle:right:'+k]
def read(n):
 b=np.asarray(Image.open(P/(n+'.png')).convert('RGB')).astype('u4');return lut[(b[:,:,0]<<16)|(b[:,:,1]<<8)|b[:,:,2]]
frames={x['name']:x for x in r['frames']}
s0=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s0[s0.index('def weights('):s0.index('def locks(')])
def evaluate(p):
 j,w=weights(np.clip(p,z['lo'],hi),z['lo'],z['n'],float(h));m=(w*~np.isin(j,z['pinTrunk'])).sum(1);return np.einsum('ij,ijk->ik',w,z['field'][j]),m
groups={}
for i in np.flatnonzero(fp>=0):groups.setdefault(int(fp[i]),[]).append(i)
records=[];rows=[];seen=set()
for yaw in [0,315]:
 n=f'visible-{a}-{yaw}-stock-identifier';cam=frames[n]['camera'];im=read(n);new=read(f'visible-{a}-{yaw}-raw{a}-identifier');targets=[ix[x]for x in ['bone:torso:T6','bone:torso:T7','bone:torso:T8','bone:right:scapula']];hits=np.argwhere((im==lower)&np.isin(new,targets));assert len(hits)
 # Camera exactly mirrors the app's ordinary orthographic lookAt and span.
 ya=yaw*np.pi/180;pi=cam['pitch'];forward=np.array([np.sin(ya)*np.cos(pi),np.sin(pi),np.cos(ya)*np.cos(pi)]);right=np.cross([0,1,0],forward);right/=np.linalg.norm(right);up=np.cross(forward,right);width,height=cam['w'],cam['h'];rel=V-np.array(cam['target'])
 U=np.c_[rel@right,rel@up,rel@forward];proj=np.c_[width/2+U[:,0]*height/cam['zoom'],height/2-U[:,1]*height/cam['zoom'],U[:,2]]
 T=proj[F];mn=T[:,:,:2].min(1);mx=T[:,:,:2].max(1);v1=T[:,1,:2]-T[:,0,:2];v2=T[:,2,:2]-T[:,0,:2];det=v1[:,0]*v2[:,1]-v1[:,1]*v2[:,0];replay=0;usable=0;guide=0;near=[];deltaStats=[]
 for py,px in hits:
  pt=np.array([px+.5,py+.5]);ids=np.flatnonzero(((pt>=mn)&(pt<=mx)).all(1)&(abs(det)>1e-12))
  if not len(ids):continue
  v=pt-T[ids,0,:2];j=(v[:,0]*v2[ids,1]-v[:,1]*v2[ids,0])/det[ids];k0=(v1[ids,0]*v[:,1]-v1[ids,1]*v[:,0])/det[ids];bc=np.c_[1-j-k0,j,k0];good=(bc>=-1e-6).all(1)
  if not good.any():continue
  ids=ids[good];bc=bc[good];depth=np.einsum('ij,ij->i',T[ids,:,2],bc);i=int(np.argmax(depth));f=int(ids[i]);b=bc[i];replay+=1
  if f not in groups:continue
  candidates=groups[f];orig=[];valid=[]
  for g in candidates:
   mapping=vp[F0[g]]
   if set(mapping)!=set(F[f]):continue
   b0=np.array([b[np.flatnonzero(F[f]==x)[0]]for x in mapping]);orig.append(b0@A[F0[g]]);valid.append(g)
  if not orig:continue
  orig=np.array(orig);rest=b@SV[F[f]]/S;out=b@V[F[f]]/S;err=np.linalg.norm(orig-rest,axis=1);i=int(np.argmin(err));source=orig[i];parent=valid[i];usable+=1
  Y,free=evaluate(source[None,:]);Y=Y[0];free=float(free[0]);d=out-Y;dl=np.linalg.norm(d);deltaStats.append(dl)
  if free<.005 or dl<.3 or err[i]>1.5:continue
  cell=tuple(np.floor(source/1.5).astype(int))
  if cell in seen:continue
  seen.add(cell);guide+=1
  rows.append(dict(source=source.tolist(),current=Y.tolist(),safeDelta=(d*min(.5/dl,1)).tolist(),weight=float(min(dl,5)*free/(1+err[i])),sourceStockRestDifferenceMm=float(err[i]),desiredDisplacementMm=float(dl),freeWeight=free,stockFace=f,sourceParent=int(parent),yaw=yaw,pixel=[int(px),int(py)],visibleBone=names[new[py,px]]))
 records.append(dict(yaw=yaw,matchedIdPixels=len(hits),stockTriangleRayHits=replay,sourceFaceMapped=usable,guide=guide,deltaQuantilesMm=np.quantile(deltaStats,[0,.5,.95,1]).tolist()if deltaStats else []))
 print(records[-1],flush=True)
rows.sort(key=lambda x:-x['weight']);rows=rows[:160]
assert rows and all(s['sourceStockRestDifferenceMm']<=1.5 for s in rows)
out=dict(scope=__doc__,candidate=seed,angle=a,rows=rows,viewRecords=records,ownerReassignment=False,releaseReady=False)
(G/f'lower-visible-edge-guide-a{a}-0330.json').write_text(json.dumps(out,indent=2));print('guide retained',len(rows),Counter(s['visibleBone']for s in rows),flush=True)
