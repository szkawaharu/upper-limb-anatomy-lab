"""Closed native source-pair reciprocal exit diagnostic at 87 degrees.
Only source-outside/current-inside points independently classified by
oriented nearest distance plus vtk enclosed-points; no open stock signed
depth claim. Transport original nearest-face direction; use actual
oriented ray exit, skip ambiguous. Research only."""
import numpy as np,json,hashlib
from pathlib import Path
import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray,vtk_to_numpy
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();R=Path('research');D=Path('../../work0730/results');OLD=Path('../results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').astype(int).reshape(-1,3);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3).astype(float)/S;labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];q=np.load(OLD/'serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;Q=q['positionsF32'].astype(float)/S;G=q['faces'].astype(int);C=q['classes'];patch=np.load(D/'repaired-direct-1.5-30730.npz');both=np.concatenate([(L*S).astype('<f4'),(Q*S).astype('<f4')]);both[patch['index']]=patch['position'];L=both[:len(L)].astype(float)/S;Q=both[len(L):].astype(float)/S
def make(v,f):
 p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True));p.SetPoints(pts);ce=vtk.vtkCellArray();ce.SetData(numpy_to_vtkIdTypeArray(np.arange(len(f)+1,dtype=np.int64)*3,deep=True),numpy_to_vtkIdTypeArray(f.astype(np.int64).ravel(),deep=True));p.SetPolys(ce)
 ed=vtk.vtkFeatureEdges();ed.SetInputData(p);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();assert ed.GetOutput().GetNumberOfCells()==0
 df=vtk.vtkImplicitPolyDataDistance();df.SetInput(p);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator();return p,df,loc
def inside(p,points):
 q=vtk.vtkPolyData();ps=vtk.vtkPoints();ps.SetData(numpy_to_vtk(points,deep=True));q.SetPoints(ps);s=vtk.vtkSelectEnclosedPoints();s.SetInputData(q);s.SetSurfaceData(p);s.SetTolerance(1e-9);s.CheckSurfaceOn();s.Update();return vtk_to_numpy(s.GetOutput().GetPointData().GetArray('SelectedPoints')).astype(bool)
def sign(df,x):return np.array([df.EvaluateFunction(a)for a in x])
def cp(l,p):
 c=[0.,0.,0.];i=vtk.reference(0);j=vtk.reference(0);d=vtk.reference(0.);l.FindClosestPoint(p,c,i,j,d);return np.array(c),int(i)
def frame(t):
 e=t[1]-t[0];e/=max(N(e),1e-20);n=np.cross(e,t[2]-t[0]);n/=max(N(n),1e-20);return np.stack([e,np.cross(n,e),n],1)
def exits(src,pose,restOther,nowOther,f,tag):
 p0,d0,l0=make(restOther,f);p1,d1,l1=make(nowOther,f)
 # Filter by posed bounding box before expensive classification.
 lo=nowOther.min(0)-.1;hi=nowOther.max(0)+.1;take=np.flatnonzero(((lo<=pose)&(pose<=hi)).all(1));v=pose[take];s0=src[take];i0=inside(p0,s0);i1=inside(p1,v);cand=np.flatnonzero(~i0&i1);ids=take[cand];a=sign(d0,src[ids]);b=sign(d1,pose[ids]);ok=(a>.1)&(b<-.1);disagreement=int((~ok).sum());ids=ids[ok];a=a[ok];b=b[ok]
 normals=np.cross(nowOther[f[:,1]]-nowOther[f[:,0]],nowOther[f[:,2]]-nowOther[f[:,0]]);normals/=np.maximum(N(normals)[:,None],1e-20)
 pts=vtk.vtkPoints();cells=vtk.vtkIdList();cell=vtk.vtkGenericCell();rows=[];miss=0
 for j,depth in zip(ids,b):
  c,i=cp(l0,src[j]);d=src[j]-c;d=frame(nowOther[f[i]])@frame(restOther[f[i]]).T@(d/max(N(d),1e-20));d/=max(N(d),1e-20)
  pts.Reset();cells.Reset();l1.IntersectWithLine(pose[j],pose[j]+d*100,0.,pts,cells,cell);hits=[]
  for k in range(cells.GetNumberOfIds()):
   hit=np.array(pts.GetPoint(k));kk=cells.GetId(k);dx=(hit-pose[j])@d
   if dx>1e-6 and normals[kk]@d>0:hits.append((float(dx),int(kk),hit))
  if not hits:miss+=1;continue
  dist,face,hit=min(hits,key=lambda h:h[0]);t=nowOther[f[face]];w=np.linalg.lstsq(np.stack([t[1]-t[0],t[2]-t[0]],1),hit-t[0],rcond=None)[0];bar=np.r_[1-w.sum(),w];rows.append((int(j),d,dist,face,bar,float(-depth)))
 print(tag,'outside/inside',len(ids),'exit',len(rows),'miss',miss,'disagree or near',disagreement,flush=True)
 if not rows:return {'ids':np.empty(0,int),'dirs':np.empty((0,3)),'dist':np.empty(0),'faces':np.empty(0,int),'bary':np.empty((0,3)),'depth':np.empty(0)},dict(tag=tag,inside=len(ids),exit=0,miss=miss,notAccepted=disagreement)
 o={'ids':np.array([r[0]for r in rows]),'dirs':np.array([r[1]for r in rows]),'dist':np.array([r[2]for r in rows]),'faces':np.array([r[3]for r in rows]),'bary':np.array([r[4]for r in rows]),'depth':np.array([r[5]for r in rows])};return o,dict(tag=tag,inside=len(ids),exit=len(rows),miss=miss,notAccepted=disagreement,poseDepth=np.quantile(o['depth'],[0,.5,.9,1]).tolist(),exitDistance=np.quantile(o['dist'],[0,.5,.9,1]).tolist())
data={};report=[]
for k in [0,7,8,9]:
 ii=np.flatnonzero(labels==k);f=F[(labels[F]==k).all(1)];mp=np.full(len(X),-1,int);mp[ii]=np.arange(len(ii));ff=mp[f]
 a,r=exits(X[ii],L[ii],Y,Q,G,f'lat{k}-to-serr');a['ids']=ii[a['ids']];a['faces']=G[a['faces']];data.update({f'lat{k}-{n}':v for n,v in a.items()});report.append(r)
 a,r=exits(Y,Q,X[ii],L[ii],ff,f'serr-to-lat{k}');a['faces']=f[a['faces']];data.update({f'serr{k}-{n}':v for n,v in a.items()});report.append(r)
np.savez_compressed(D/'direct-pair-inside0730.npz',**data);(D/'direct-pair-inside0730.json').write_text(json.dumps({'scope':__doc__,'rows':report,'releaseReady':False},indent=2))
