"""Map exact pinned native source lat/serratus mesh points to the closest
original stock REST triangle, retain barycentric stock motion and weight.
This identifies pre-existing zero-motion source areas; no new hard anchors
or clinical attachment claims. Exact source inputs independently verified."""
import numpy as np,json,hashlib,sys
from pathlib import Path
import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
R=Path('research');D=Path('../../work0800/results');O=Path('../results');Q=Path('../../work0730/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1)
P0=Path('/tmp/native-lat-field0200');m=json.load(open(P0/'manifest.json'))
def nr(k):
 f=m['files'][k];b=(P0/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
lf=nr('faces').reshape(-1,3).astype(int);lat=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load(O/'serratus-native-repaired-870700.npz');serr=q['positionsF32'];G=q['faces'].astype(int);orig=np.r_[lat,serr];nlat=len(lat);p=Q/'combined-serr-self0730.npz';assert H(p.read_bytes())=='181dc5569bbc5d92d1de0f8e63be54160210fa06e91f87f3506718ed2148df38';patch=np.load(p);cur=orig.copy();cur[patch['index']]=patch['position'];cur=cur.astype(float)/S
P=Path('/tmp/stock-native0700');r=json.load(open(P/'receipt.json'));assert r['allPassed'];pose=next(x for x in r['poses']if x['angle']==87)
def stock(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype)
idx=nr('sourceIndex');pins=idx[nr('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];fixed=set(pins.tolist())
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());cLat=np.zeros(len(lat),bool);cLat[list(fixed)]=True;cS=q['classes']!=0
meshes={'v59Lat':(nr('sourceFloat32').astype(float)/S,lf,cur[:nlat],cLat,labels),'v58Serratus':(q['restF32'].astype(float)/S,G,cur[nlat:],cS,np.zeros(len(serr),int))}
def locator(X,F):
 p=vtk.vtkPoints();p.SetData(numpy_to_vtk(np.ascontiguousarray(X),deep=True));c=vtk.vtkCellArray();conn=np.ascontiguousarray(np.c_[np.full(len(F),3),F].astype(np.int64)).ravel();c.SetCells(len(F),numpy_to_vtkIdTypeArray(conn,deep=True));po=vtk.vtkPolyData();po.SetPoints(p);po.SetPolys(c);l=vtk.vtkStaticCellLocator();l.SetDataSet(po);l.BuildLocator();return l
summ=[]
for k,(X,F,Y,fix,labs) in meshes.items():
 row=next(x for x in r['source']if x['id']==k);sx=stock(P/'reference',row['files']['rest'],'<f4').reshape(-1,3).astype(float)/S;sf=stock(P/'reference',row['files']['faces'],'<u4').reshape(-1,3).astype(int);sy=stock(P,pose['files'][k],'<f4').reshape(-1,3).astype(float)/S;sw=stock(P/'reference',row['files']['weights'],'<f4');loc=locator(sx,sf)
 ids=np.empty(len(X),int);near=np.empty_like(X);dist=np.empty(len(X))
 for i,v in enumerate(X):
  pt=[0.,0.,0.];ci=vtk.reference(0);si=vtk.reference(0);dd=vtk.reference(0.);loc.FindClosestPoint(v,pt,ci,si,dd);ids[i]=int(ci);near[i]=pt;dist[i]=np.sqrt(float(dd))
  if i%30000==0:print(k,i,flush=True)
 a,b,c=sx[sf[ids]].transpose(1,0,2);u=b-a;v=c-a;w=near-a;uu=np.einsum('ni,ni->n',u,u);uv=np.einsum('ni,ni->n',u,v);vv=np.einsum('ni,ni->n',v,v);wu=np.einsum('ni,ni->n',w,u);wv=np.einsum('ni,ni->n',w,v);den=uu*vv-uv*uv;assert (den>0).all();b1=(wu*vv-wv*uv)/den;b2=(wv*uu-wu*uv)/den;bary=np.c_[1-b1-b2,b1,b2];assert np.max(N(np.einsum('ni,nij->nj',bary,sx[sf[ids]])-near))<1e-5
 assert bary.min()>-1e-5
 disp=np.einsum('ni,nij->nj',bary,(sy-sx)[sf[ids]]);weight=np.einsum('ni,ni->n',bary,sw[sf[ids]]);native=Y-X
 # Stock zero-motion relation exact only when all three stock vertex deltas 0.
 zero=np.all((sy-sx)[sf[ids]]==0,axis=(1,2));E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);grad=N(disp[E[:,1]]-disp[E[:,0]])/le
 p=D/f'{k}-stock-map0800.npz';np.savez_compressed(p,face=ids.astype('<u4'),bary=bary.astype('<f8'),distance=dist.astype('<f4'),stockMotion=disp.astype('<f4'),stockWeight=weight.astype('<f4'),stockZero=zero,baseMotion=native.astype('<f4'))
 s={'muscle':k,'vertices':len(X),'mappedSHA':H(p.read_bytes()),'distanceMm':np.quantile(dist,[0,.5,.9,.99,1]).tolist(),'stockZero':int(zero.sum()),'zeroAndNativeMovedOver10':int((zero&(N(native)>10)).sum()),'zeroAndNativeMovedOver30':int((zero&(N(native)>30)).sum()),'stockDisplacementGradientRatio':np.quantile(grad,[0,.5,.9,.99,.999,1]).tolist(),'sheets':[]}
 for l in np.unique(labs):
  ix=labs==l
  if ix.sum()<10:continue
  z=zero&ix;d=N(native[ix]);a=N(disp[ix]);s['sheets'].append({'sheet':int(l),'vertices':int(ix.sum()),'stockZero':int(z.sum()),'zeroNativeMedianMotionMm':float(np.median(N(native[z])))if z.any()else None,'zeroNativeMaxMotionMm':float(N(native[z]).max())if z.any()else None,'nativeMotionQuantile':np.quantile(d,[0,.1,.5,.9,1]).tolist(),'stockMotionQuantile':np.quantile(a,[0,.1,.5,.9,1]).tolist(),'fixed':int(fix[ix].sum())})
 summ.append(s);print(json.dumps(s),flush=True);(D/'stock-native-material-map0800.json').write_text(json.dumps({'scope':__doc__,'rows':summ,'releaseReady':False},indent=2))
