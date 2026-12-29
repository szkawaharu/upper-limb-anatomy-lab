"""Research static 87-degree alternative broad material field using
verified original reference source target, clipped by necessary geodesic pin bounds
and inter-body clearance envelope. Fixed supports unchanged. No additional hard anatomical supports:
all already-fixed source owners/coincident seams retain exact bytes.
ARAP local-rotation energy, not acceptance. Shape and actual-source CPU
visual metrics are separate; exact bone/self/contact tests required."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time,ctypes as C
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.sparse.csgraph import dijkstra
R=Path('research');D=Path('../../work0800/results');OUT=Path('../../work0830/results');O=Path('../results');Q=Path('../../work0730/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1)
P0=Path('/tmp/native-lat-field0200');m=json.load(open(P0/'manifest.json'))
def nr(k):
 f=m['files'][k];b=(P0/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
lf=nr('faces').reshape(-1,3).astype(int);lat=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load(O/'serratus-native-repaired-870700.npz');serr=q['positionsF32'];G=q['faces'].astype(int);orig=np.r_[lat,serr];nlat=len(lat);p=Q/'combined-serr-self0730.npz';assert H(p.read_bytes())=='181dc5569bbc5d92d1de0f8e63be54160210fa06e91f87f3506718ed2148df38';patch=np.load(p);raw=orig.copy();raw[patch['index']]=patch['position'];patch=np.load(D/'localarap-risk-revert-40800.npz');raw[patch['index']]=patch['position'];cur=raw.astype(float)/S
idx=nr('sourceIndex');pins=idx[nr('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];fixed=set(pins.tolist())
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());cLat=np.zeros(len(lat),bool);cLat[list(fixed)]=True;cS=q['classes']!=0
meshes={'v59Lat':(nr('sourceFloat32').astype(float)/S,lf,cur[:nlat],cLat,labels),'v58Serratus':(q['restF32'].astype(float)/S,G,cur[nlat:],cS,np.zeros(len(serr),int))}
# CPU coverage metrics are an actual-pixel corroborating diagnostic (not real rendering).
lib=C.CDLL(str((D/'raster0800.so').resolve()));fn=lib.raster;fn.argtypes=[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.uint32,flags='C_CONTIGUOUS'),C.c_int64,C.c_int,C.c_int,C.c_int,np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.float32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.float32,flags='C_CONTIGUOUS')]
cache=np.load(D/'raster-cache0800.npz');names=list(cache['names']);bones=np.arange(17,len(names));cams=json.load(open(D/'visual-layer0800.json'))['rows']
def cam_params(cam):
 yaw=cam['yaw'];pitch=cam['pitch'];tar=np.array(cam['target']);z=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);x=np.cross([0,1,0],z);x/=N(x);y=np.cross(z,x);return tar,x,y,z,cam['h']/cam['zoom']
def visual(data):
 results=[]
 for c in cams:
  view=c['view'];cam=c['camera'];w,h=cam['w'],cam['h'];depth=cache[view+'-bgdepth'].copy();lab=cache[view+'-bgid'].copy();face=np.full((h,w),-1,np.int32);bu=np.zeros((h,w),np.float32);bv=bu.copy();tar,x,y,z,sc=cam_params(cam)
  for k,(X,F,Y,fix,lab0) in meshes.items():
   v=data.get(k,Y)*S-tar;t=np.ascontiguousarray(np.c_[w/2+v@x*sc,h/2-v@y*sc,v@z]);fn(t,np.ascontiguousarray(F,dtype=np.uint32),len(F),w,h,names.index(k),depth,lab,face,bu,bv)
  old=np.isin(cache[view+'-guarded-id'],bones);now=np.isin(lab,bones);target=cache[view+'-confirmed'];results.append({'view':view,'confirmedRecovered':int((target&~now&(lab>=0)).sum()),'confirmedTotal':int(target.sum()),'recoveredFromCurrentCPU':int((old&~now&(lab>=0)).sum()),'newBoneVsGuardedCPU':int((now&~old).sum()),'newBoneWhereStockActualRed':int((now&~old&cache[view+'-actualStockRed']).sum()),'boneCount':int(now.sum())})
 return results
def metrics(X,F,Z,labs):
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);ar=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));e=N(Z[E[:,1]]-Z[E[:,0]])/le;a=N(np.cross(Z[F[:,1]]-Z[F[:,0]],Z[F[:,2]]-Z[F[:,0]]))/ar
 def vol(v,f,ctr):
  t=v[f]-ctr;return float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6)
 vo={};parts=[]
 for k in np.unique(labs):
  f=F[(labs[F]==k).all(1)]
  if len(f)<20:continue
  ctr=X[np.unique(f)].mean(0);rv=vol(X,f,ctr);vo[str(k)]=vol(Z,f,ctr)/rv
  em=(labs[E[:,0]]==k)&(labs[E[:,1]]==k);am=(labs[F]==k).all(1);parts.append({'id':int(k),'edgeBad':int((((e<.5)|(e>2))&em).sum()),'faceBad':int((((a<.5)|(a>2))&am).sum())})
 return {'edgeBad':int(((e<.5)|(e>2)).sum()),'faceBad':int(((a<.5)|(a>2)).sum()),'volumes':vo,'parts':parts}
# Screened displacement field on current exact mesh, bounded by
# the geometric clearance guard, source geodesic target and original owners.
# Guard cap is not a proof of contact safety; independent exact audits follow.
CLEAR=np.load(OUT/'root-clearance0830.npz')
# The initial clearance stage used stock trap separately.
# Include exact corrected trap at each affected vertex before solving.
import vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
tr=np.load(Q/'trap87-corrected0730.npz');tv=tr['position'].astype(float)/S;tf=tr['faces'];assert H(tr['position'].astype('<f4').tobytes())=='e86b3c2680a03d8dd1de46da3924f89756bc7144c39579d58ea7e33fb21ac70c'
poly=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(tv,deep=True));poly.SetPoints(pts);cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtk(np.arange(0,3*(len(tf)+1),3,dtype=np.int64),deep=True),numpy_to_vtk(np.ascontiguousarray(tf,dtype=np.int64).ravel(),deep=True));poly.SetPolys(cells);b=vtk.vtkImplicitPolyDataDistance();b.SetInput(poly);o=vtk.vtkDoubleArray();o.SetNumberOfComponents(1)
md=CLEAR['other'].astype(float);bd=CLEAR['bone'].astype(float);ix=np.flatnonzero(N(np.maximum(np.maximum(tv.min(0)-cur,cur-tv.max(0)),0))<=md);o.SetNumberOfTuples(len(ix));b.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(cur[ix]),deep=False),o);md[ix]=np.minimum(md[ix],np.abs(vtk_to_numpy(o)));Ffull=np.r_[lf,G+nlat];diam=N(cur[Ffull[:,[1,2,0]]]-cur[Ffull]).max(1)
def incident(d):
 f=np.maximum(d[Ffull].max(1)-diam,0);out=d.copy();np.minimum.at(out,Ffull.ravel(),np.repeat(f,3));return out
im=incident(md);ib=incident(bd)
# CPU diagnostics use the latest exact reference, in addition to the prior guarded stock-derived mask.
def layer(data,c):
 view=c['view'];cam=c['camera'];w,h=cam['w'],cam['h'];depth=cache[view+'-bgdepth'].copy();lab=cache[view+'-bgid'].copy();face=np.full((h,w),-1,np.int32);bu=np.zeros((h,w),np.float32);bv=bu.copy();tar,x,y,z,sc=cam_params(cam)
 for k,(X,F,Y,fix,lab0) in meshes.items():
  v=data.get(k,Y)*S-tar;t=np.ascontiguousarray(np.c_[w/2+v@x*sc,h/2-v@y*sc,v@z]);fn(t,np.ascontiguousarray(F,dtype=np.uint32),len(F),w,h,names.index(k),depth,lab,face,bu,bv)
 return lab
baseMasks=[np.isin(layer({},c),bones) for c in cams]
def vis(data):
 out=[]
 for c,old in zip(cams,baseMasks):
  view=c['view'];lab=layer(data,c);now=np.isin(lab,bones);target=cache[view+'-confirmed']
  out.append({'view':view,'newConfirmedRecovered':int((target&old&~now&(lab>=0)).sum()),'newBonePixels':int((now&~old).sum()),'newStockActualRedBonePixels':int((now&~old&cache[view+'-actualStockRed']).sum()),'totalConfirmedRecoveredVsOriginalGuard':int((target&~now&(lab>=0)).sum()),'allRecovered':int((old&~now&(lab>=0)).sum())})
 return out
def pbd(p,y,x,f,e,pin,cap):
 n=len(x);ia,ib=e.T;le=N(x[ia]-x[ib]);Ae=N(np.cross(x[f[:,1]]-x[f[:,0]],x[f[:,2]]-x[f[:,0]]));ctr=x.mean(0)
 def vol(z):
  t=z[f]-ctr;return float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6)
 rv=vol(x);vb=vol(y);invm=(~pin).astype(float)
 def bm(z):
  l=N(z[ia]-z[ib])/le;aa=N(np.cross(z[f[:,1]]-z[f[:,0]],z[f[:,2]]-z[f[:,0]]))/Ae;return (int(((l<.5)|(l>2)).sum()),int(((aa<.5)|(aa>2)).sum()),vol(z)/rv)
 def project(z):
  d=z-y;n=N(d);z=y+d*np.minimum(1,cap/np.maximum(n,1e-30))[:,None];z[pin]=y[pin];return z
 def add(g,c,ids,vals,active):
  ids=ids[active];v=vals[active]
  for j in range(3):g[:,j]+=np.bincount(ids,weights=v[:,j],minlength=n)
  c+=np.bincount(ids,weights=np.ones(len(ids)),minlength=n)
 p=project(p);print('raw',bm(p),float(N(p-y).max()),flush=True)
 for it in range(160):
  g=np.zeros_like(p);count=np.zeros(n);u=p[ia]-p[ib];ln=N(u);er=ln/le;targetLen=np.clip(er,.5008,1.9992)*le;err=ln-targetLen;active=(np.abs(err)>1e-12)&(invm[ia]+invm[ib]>0);den=np.maximum(invm[ia]+invm[ib],1);d=(err/(np.maximum(ln,1e-30)*den))[:,None]*u
  add(g,count,ia,-d*invm[ia,None],active&(invm[ia]>0));add(g,count,ib,d*invm[ib,None],active&(invm[ib]>0))
  a0,b0,c0=p[f].transpose(1,0,2);ab=b0-a0;ac=c0-a0;cross=np.cross(ab,ac);an=N(cross);nr=cross/np.maximum(an[:,None],1e-30);grb=np.cross(ac,nr);grc=np.cross(nr,ab);gra=-grb-grc;ar=an/Ae;err=an-np.clip(ar,.5008,1.9992)*Ae;den=np.sum(np.stack([N(gra)**2,N(grb)**2,N(grc)**2],1)*invm[f],1);sel=(np.abs(err)>1e-12)&(den>1e-30);df=err/np.maximum(den,1e-30)
  for j,gr in enumerate([gra,grb,grc]):add(g,count,f[:,j],-df[:,None]*gr*invm[f[:,j],None],sel&(invm[f[:,j]]>0))
  p=project(p+.8*g/np.maximum(count[:,None],1))
  # Preserve the baseline volume within source band. If it already has margin,
  # use that margin rather than add motion to a separate healthy region.
  if it%4==0:
   vc=vol(p);vv=vc/rv;vt=np.clip(vv,max(.95005,vb/rv-.002),min(1.04995,vb/rv+.002))*rv
   if abs(vt-vc)>1e-9:
    a=p[f]-ctr;vg=np.zeros_like(p)
    for j in range(3):np.add.at(vg,f[:,j],np.cross(a[:,(j+1)%3],a[:,(j+2)%3])/6)
    vg[pin]=0;dp=(vt-vc)*vg/max(float(np.sum(vg*vg)),1e-30);p=project(p+np.clip(dp,-.04,.04)*.7)
  if it%10==0:
   z=(p*S).astype('<f4').astype(float)/S;be,bf,vv=bm(z)
   if be==bf==0 and .95<=vv<=1.05:return z,(be,bf,vv,it+1)
  if it%50==0:print('project',it,bm(p),flush=True)
 z=(p*S).astype('<f4').astype(float)/S;return z,(*bm(z),it+1)
import sys
tag=sys.argv[1] if len(sys.argv)>1 else 'root-soft-0.15-0.2-v59Lat-70830'
risk=np.load(OUT/(tag+'-risk0830.npz'))['risk'];trial=np.load(OUT/(tag+'.npz'));target=orig.copy();target[trial['index']]=trial['position'];target=target.astype(float)/S
X,F,Y,fix,labs=meshes['v59Lat'];I=np.flatnonzero(labs==7);mp=np.full(len(X),-1,int);mp[I]=np.arange(len(I));f=mp[F[(labs[F]==7).all(1)]];x=X[I];y=Y[I];delta=target[I]-y;fixed=fix[I]|np.isin(I,risk);n=len(I);E=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);a,b=E.T;le=N(x[a]-x[b]);graph=coo_matrix((np.r_[le,le],(np.r_[a,b],np.r_[b,a])),shape=(n,n)).tocsr();dr=dijkstra(graph,indices=np.flatnonzero(np.isin(I,risk)),min_only=True)
ww=[]
for width in [2.,4.,6.,10.]:
 t=np.clip(dr/width,0,1);t=t*t*(3-2*t);d=delta*t[:,None];d[fixed]=0
 # Do not enlarge motion in risk neighborhoods compared with rejected field.
 cap=np.minimum(np.maximum(md[I]-.08,0)*.5,np.maximum(bd[I]-.08,0)*.8);cap=np.minimum(cap,5)*t;cap[fixed]=0
 # PBD with tighter target neighborhood; cap permits shape correction but no
 # restored collision-risk vertex can be relocated by projection.
 z,bm=pbd(y+d,y,x,f,E,fixed,cap);assert np.array_equal(z[fixed],y[fixed])
 if bm[0] or bm[1] or not .95<=bm[2]<=1.05:
  for scale in [.8,.5,.25]:
   z,bm=pbd(y+d*scale,y,x,f,E,fixed,cap*scale)
   if bm[0]==bm[1]==0 and .95<=bm[2]<=1.05:break
  else:print('reject',width,bm,flush=True);continue
 V=Y.copy();V[I]=z;data={'v59Lat':V};v=np.r_[V,meshes['v58Serratus'][2]];q=(v*S).astype('<f4');assert np.array_equal(q[:nlat][cLat],raw[:nlat][cLat])and np.array_equal(q[nlat:][cS],raw[nlat:][cS]);idx=np.flatnonzero((q!=orig).any(1));out=OUT/f'root-risk-{width:g}-taper0830.npz';np.savez_compressed(out,index=idx.astype('<u4'),position=q[idx],latCount=nlat)
 w=np.load(D/'v59Lat-stock-map0800.npz');m0=(w['stockZero'][I])&(N(y-x)>30);new=N(z-x);old=N(y-x)
 row={'widthMm':width,'file':out.name,'candidateSHA':H(out.read_bytes()),'metric':bm,'allShape':metrics(X,F,V,labs),'maxIncrementMm':float(N(z-y).max()),'affected':int((z!=y).any(1).sum()),'riskCount':int(np.isin(I,risk).sum()),'largeMotionMeanReduction':float((old-new)[m0].mean()),'visual':vis(data)}
 print(json.dumps(row),flush=True);ww.append(row);(OUT/'root-risk-taper0830.json').write_text(json.dumps({'scope':'risk-driven source-preserving correction; each new contact guard returns to prior accepted pose; no new anatomical supports; independent exact tests required','rows':ww,'releaseReady':False},indent=2))
