"""Simultaneous six-DOF rotations of clavicle and scapula, fixed original
SC/AC/GH centers and humeral world orientation. Source mesh signed-distance
sample constraints for three moving bones and selected exact torso surfaces.
Source-relative/absolute contact diagnostics; not a clinical model or release."""
import importlib.util
spec=importlib.util.spec_from_file_location('s','work0730/ac-source0730.py');z=importlib.util.module_from_spec(spec);spec.loader.exec_module(z)
import numpy as np,json,sys,time,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
from scipy.spatial.transform import Rotation as R
from scipy.optimize import minimize
N=lambda v:np.linalg.norm(v,axis=-1); O=z.O;scale=z.S
grid=json.loads((O/'rig-grid0730.json').read_text());L={k:np.array(v)/scale-z.ac for k,v in grid['fixture']['landmarks'].items()};sc=L['SC'];gh=L['GH']
p,a=map(int,sys.argv[1:3]);weights=[float(v)for v in sys.argv[3:]]or [1.,4.]
row=next(v for v in json.loads((O/'ac-coupled0730.json').read_text())if v['angle']==a and v['plane']==p);b=row['baseBones'];oldC=R.from_quat(b['clavicle']['q']);oldS=R.from_quat(b['scapula']['q']);H=R.from_quat(b['humerus']['q']);oldAC=np.array(b['scapula']['p'])/scale-z.ac;oldGH=np.array(b['humerus']['p'])/scale-z.ac
def part(k):
 if k in ['scapula','clavicle','humerus']:X,F,E,poly,di=z.part(k)
 else:
  P=O/'coupled-torso';X=np.fromfile(P/f'{k}.f32','<f4').reshape(-1,3).astype(float)/scale-z.ac;F=np.fromfile(P/f'{k}.u32','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0)
  poly=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(X,deep=True));poly.SetPoints(pt);cells=vtk.vtkCellArray();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));poly.SetPolys(cells);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(poly)
 ed=vtk.vtkFeatureEdges();ed.SetInputData(poly);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update()
 s=z.samples(X,F,E);return {'X':X,'F':F,'samples':s,'di':di,'poly':poly,'lo':X.min(0),'hi':X.max(0),'closed':ed.GetOutput().GetNumberOfCells()==0}
names=['scapula','clavicle','humerus','manubrium','R1','R2','R3','R4','R5','R6','R7','R8'];ds={k:part(k)for k in names};print([(k,v['closed'],len(v['samples']))for k,v in ds.items()],flush=True)
def pose(v):
 C=R.from_rotvec(np.deg2rad(v[:3]))*oldC;S=R.from_rotvec(np.deg2rad(v[3:]))*oldS
 AC=sc+C.apply(-sc);GH=AC+S.apply(gh)
 return {'clavicle':(C,sc,sc),'scapula':(S,AC,np.zeros(3)),'humerus':(H,GH,gh)}
I=(R.identity(),np.zeros(3),np.zeros(3))
def trans(x,k,l,r):
 q,t,o=r.get(k,I);qq,tt,oo=r.get(l,I);return qq.inv().apply(q.apply(x-o)+t-tt)+oo
def lower(k,l,x,r):
 xx=trans(x,k,l,r);d=ds[l];lo,hi=d['lo'],d['hi'];lb=N(np.maximum(np.maximum(lo-xx,xx-hi),0));return xx,lb
def evaldist(k,l,x,r,guard=.15):
 xx,lb=lower(k,l,x,r);m=lb<guard;out=lb.copy();out[m]=z.dist(ds[l]['di'],xx[m]);return out
# Sample pools are all source vertex/edge/face IDs in fixed joint neighborhoods
# or entire stationary bone and moving shoulder surfaces. AABB distance lower
# bound safely discards points >margin only, no distance sign guessed inside.
sets=[]
pairs=[('scapula','clavicle',np.zeros(3),35),('humerus','scapula',gh,65),('clavicle','humerus',None,None),('clavicle','manubrium',None,None),('clavicle','R1',None,None),('clavicle','R2',None,None)]
pairs += [('scapula','R'+str(i),None,None)for i in range(1,9)]
for k,l,c,rad in pairs:
 for k,l in [(k,l),(l,k)]:
  if not ds[l]['closed']:print('SKIP open',k,l,flush=True);continue
  x=ds[k]['samples']
  if c is not None:x=x[N(x-c)<rad]
  # Restrict topology only by joint local neighborhood for linked pairs;
  # torso checks use whole sample sets (dedup source points).
  sets.append((k,l,x))
def vfrom(b):
 return np.rad2deg(np.r_[(R.from_quat(b['clavicle']['q'])*oldC.inv()).as_rotvec(),(R.from_quat(b['scapula']['q'])*oldS.inv()).as_rotvec()])
init=[np.zeros(6),vfrom(next(v['bones']for v in row['variants']if v['mode']==1.))]
pp=O/f'ac-gh-p{p}-a{a}.json'
if pp.exists():init += [vfrom(v['bones'])for v in json.loads(pp.read_text())if v['marginPass']]
def full(v):
 r=pose(v);return [evaldist(k,l,x,r)for k,l,x in sets]
def metrics(d):return [{'pair':[k,l],'min':float(q.min(initial=1e9)),'penetrated':int((q<0).sum()),'samples':len(q)}for (k,l,_),q in zip(sets,d)]
print('precompute active constraints',len(sets),flush=True);t=time.time()
# Seed with full samples at original and two most distinct corrected poses.
seeds=[(v,full(v))for v in [init[0],init[1],init[-1]]];print('seed seconds',time.time()-t,flush=True)
margin=.04; ids=[]
for j,(k,l,x)in enumerate(sets):
 ix=[]
 for v,d in seeds:
  q=d[j];i=np.argsort(q)[:20];i=i[q[i]<.2];ix.extend(i.tolist())
 ids.append(np.unique(ix).astype(int))
print('active',[(sets[j][:2],len(i))for j,i in enumerate(ids)if len(i)],flush=True)
def run(weight,seed):
 v=seed.copy();valid=[];out=[]
 def obj(v):
  r=pose(v);AC=r['scapula'][1];GH=r['humerus'][1];rel=r['clavicle'][0].inv()*r['scapula'][0];oldrel=oldC.inv()*oldS;dr=np.rad2deg((rel*oldrel.inv()).as_rotvec())
  return (np.dot(v,v)+.28*np.dot(dr,dr))/100+weight*np.dot(GH-oldGH,GH-oldGH)/25+.15*np.dot(AC-oldAC,AC-oldAC)/25
 def cons(v):
  r=pose(v);return np.concatenate([evaldist(k,l,x[i],r)-margin for (k,l,x),i in zip(sets,ids)if len(i)])
 for i in range(14):
  sol=minimize(obj,v,method='SLSQP',constraints=[{'type':'ineq','fun':cons}],bounds=[(-50,50)]*6,options={'maxiter':100,'ftol':1e-9})
  v=sol.x;t=time.time();d=full(v);m=metrics(d);r=pose(v)
  print('iter',weight,i,sol.success,'min',min(q['min']for q in m),'GH',N(r['humerus'][1]-oldGH),'active',sum(map(len,ids)),'sec',time.time()-t,[(q['pair'],round(q['min'],4))for q in m if q['min']<margin-1e-5],flush=True)
  out.append({'iter':i,'objective':float(sol.fun),'constraints':m,'v':v.tolist()})
  if min(q['min']for q in m)>=margin-1e-5:valid.append((obj(v),v.copy(),m));break
  changed=False
  for j,q in enumerate(d):
   ix=np.argsort(q)[:24];ix=ix[q[ix]<margin+1e-5];old=len(ids[j]);ids[j]=np.unique(np.r_[ids[j],ix]).astype(int);changed|=old!=len(ids[j])
  if not changed:break
 if valid:_,v,m=min(valid,key=lambda q:q[0])
 r=pose(v);bones={k:{'q':q.as_quat().tolist(),'p':((t+z.ac)*scale).tolist(),'rest':b[k]['rest']}for k,(q,t,o) in r.items()}
 return {'plane':p,'angle':a,'weightGH':weight,'sampleMarginMm':margin,'marginPass':bool(valid),'GHshiftMm':float(N(r['humerus'][1]-oldGH)),'ACshiftMm':float(N(r['scapula'][1]-oldAC)),'clavicleCorrectionDeg':float(N(v[:3])),'scapulaCorrectionDeg':float(N(v[3:])),'bones':bones,'baseBones':b,'rows':m,'iterations':out,'releaseReady':False}
out=[]
for weight in weights:
 t=time.time();v=run(weight,init[-1]);out.append(v);(O/f'ac-body-solve-p{p}-a{a}.json').write_text(json.dumps(out,separators=(',',':')));print('DONE',weight,v['marginPass'],v['GHshiftMm'],v['clavicleCorrectionDeg'],v['scapulaCorrectionDeg'],time.time()-t,flush=True)
