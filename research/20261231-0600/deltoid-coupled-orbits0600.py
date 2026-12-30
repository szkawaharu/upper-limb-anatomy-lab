"""Pointwise scalar orbit screen for new coupled mid/posterior deltoid bone-adverse samples
from stockfit at 30/60/90/135/171. Retain original owner and no greater
source-depth allowance than stock on scapula/humerus/clavicle. Sample
vertices underlying adverse samples, no joint or continuous proof."""
from pathlib import Path
import numpy as np,json,sys,hashlib,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
src=Path('work0600/deltoid-coupled0600.py').read_text();exec(compile(src[:src.index('base=[]')],'deltoid-source','exec'))
tag='deltcoupled4-det';r=json.load(open(O/(tag+'.json')));terms=np.array(r['terms']);A,G=basis(z,terms);raw=A@np.array(r['selected']['params']);t0,fac=smoothclip(raw)
want=set();by={}
for k0,sl in zip(keys,regions):
 EE=np.unique(np.sort(fs[keys.index(k0)][:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0)-sl.start;FF=fs[keys.index(k0)]-sl.start;nv=sl.stop-sl.start
 for angle in angles:
  p=O/f'{k0}-{tag}-{angle}-bone-delta0600.json'
  if not p.exists():continue
  d=json.load(open(p));ix=np.unique([i for q in d['rows']for i in q.get('newBadSampleIDs',[]) ]).astype(int);v=ix[ix<nv];e=ix[(ix>=nv)&(ix<nv+len(EE))]-nv;f=ix[ix>=nv+len(EE)]-nv-len(EE);iv=np.unique(np.r_[v,EE[e].ravel(),FF[f].ravel()])+sl.start;want.update(map(int,iv));by[k0+':'+str(angle)]=len(iv)
ids=np.array(sorted(want));ids=ids[~pin[ids]];print('adverse sample underlying original vertices',len(ids),'by',by,flush=True);grid=np.linspace(0,1,101);good={a:np.ones((len(ids),len(grid)),bool)for a in angles};positions={}
for a in angles:
 RA,ta,r0,om,th,K,K2,vel,u,YA,YB=poses[a];ta0=grid[:,None,None];tv=(ta0*np.eye(3)+(1-np.cos(th*ta0))/th**2*K+(th*ta0-np.sin(th*ta0))/th**3*K2)@vel;W=Rotation.from_rotvec(grid[:,None]*om).as_matrix();Y=np.einsum('mij,nj->nmi',W,X[ids]-r0)+r0+tv[None,:,:];positions[a]=(RA.apply(Y.reshape(-1,3))+ta).reshape(len(ids),len(grid),3)
atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);verified={x['id']:x for x in atlas['verified']};rows=[]
for name,fn in [('scapula','FMA13395'),('humerus','FMA23130'),('clavicle','FMA13322')]:
 p=Path('/tmp/atlas0530')/(fn+'.stl');assert hashlib.sha256(p.read_bytes()).hexdigest()==verified[fn]['sha256'];sr=vtk.vtkSTLReader();sr.SetFileName(str(p));sr.Update();b=sr.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];lo=v.min(0);hi=v.max(0);b.GetPoints().SetData(numpy_to_vtk(v,deep=True));b.Modified();ed=vtk.vtkFeatureEdges();ed.SetInputData(b);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();assert not ed.GetOutput().GetNumberOfCells();di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b)
 def dep(v):
  out=np.zeros(len(v));m=((v>=lo)&(v<=hi)).all(1);out[m]=np.maximum(-np.array([di.EvaluateFunction(x)for x in v[m]]),0);return out
 src=dep(X[ids])
 for a in angles:
  q=rigs[a][name];rot=Rotation.from_quat(q['q']);off=np.array(q['p'])/S;rest=np.array(q['rest'])/S;back=lambda Y:rot.inv().apply(Y-off)+rest;ref=dep(back(stock[a][ids].astype(float)/S));allow=np.maximum(src+.1,ref)
  d=dep(back(positions[a].reshape(-1,3))).reshape(len(ids),len(grid));g=d<=allow[:,None]+1e-7;good[a]&=g;rows.append({'angle':a,'bone':name,'pointwiseClear':int(g.any(1).sum()),'sampledCandidates':int(g.sum())});print(rows[-1],flush=True)
allgood=np.logical_and.reduce(list(good.values()))
# Retain modeled movement floor and near-source A guidance exactly as stockfit.
gg=np.linspace(0,1,81);L=np.zeros((len(X),len(gg)))
for i,t in enumerate(gg):
 for a in angles:
  Y,_=pose(np.full(len(X),t),a);L[:,i]+=np.sum((Y-stock[a].astype(float)/S)**2,1)
target0=gg[np.argmin(L,axis=1)];target0[pin]=w[pin];lower=np.zeros(len(X));upper=np.ones(len(X));lower[softB]=np.maximum(.8*w[softB],target0[softB]-.14);upper[softA]=np.minimum(.6,w[softA]*2+.08);hard=(grid[None,:]>=lower[ids,None])&(grid[None,:]<=upper[ids,None]);both=allgood&hard
def seg(row):
 e=np.r_[False,row,False].astype(int);first=np.flatnonzero(np.diff(e)==1);last=np.flatnonzero(np.diff(e)==-1)-1;return [[float(grid[i]),float(grid[j])]for i,j in zip(first,last)]
delta=np.where(both,np.abs(grid[None,:]-t0[ids,None]),np.inf);nearest=grid[np.argmin(delta,axis=1)]
out={'scope':'Pointwise exact-rig scalar scan approximate signed bone depth; no joint proof.','tag':tag,'vertices':len(ids),'byAngle':by,'allAnglesClear':int(allgood.any(1).sum()),'withOriginalMotionGuide':int(both.any(1).sum()),'sampledNoClearIDs':ids[~both.any(1)].tolist(),'medianNearestChange':float(np.median(delta.min(1)[both.any(1)]))if both.any()else None,'rows':rows,'perVertex':[{'id':int(i),'muscle':next(k0 for k0,ss in zip(keys,regions)if ss.start<=i<ss.stop),'sourceID':int(i-next(ss.start for ss in regions if ss.start<=i<ss.stop)),'currentWeight':float(t0[i]),'nearestClear':float(nearest[j])if both[j].any()else None,'sharedSegments':seg(both[j]),'rawPoseOnlySegments':seg(allgood[j]),'perAngle':{str(a):seg(good[a][j]&hard[j])for a in angles}}for j,i in enumerate(ids)],'releaseReady':False}
(O/'deltoid-coupled-orbits0600.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k not in ('perVertex','sampledNoClearIDs','rows')},flush=True)
