"""Source-local support diagnosis for the remaining high135 middle
trapezius raw dense bone witnesses. Distinguish true fixed raw points
from coarse support locking. Original ownership unchanged."""
from pathlib import Path
import sys
s=Path('research/20261231-1830/middle-high-chart1830.py').read_text()
exec(compile(s[:s.index("exec(compile(s,'middle-high-chart1830','exec'))")],'residual-source','exec'))
# Only definitions for source and actual rig, not chart optimization.
exec(compile(s[:s.index("rs=json.load")].replace("import gzip\n",""),'residual-prep','exec'))
import vtk
from vtk.util.numpy_support import vtk_to_numpy
nd=load('nd','research/20261231-1330/native-depth1330.py')
z=np.load(D/(sys.argv[3]+'.npz'));assert float(z['step'])==h
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);rawXs=np.r_[X,X[E].mean(1),X[F].mean(1)];Q0=np.load(D/'middle-canonical-partition-h4-p000/middle-canonical-partition1430.npz');Xh=Q0['source']/S;Fh=Q0['faces'];Eh=np.unique(np.sort(Fh[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Xs=np.unique(np.r_[rawXs,Xh,Xh[Eh].mean(1),Xh[Fh].mean(1)],axis=0);j,W0=g.weights(Xs,z['lo'],z['n'],h);Y=np.einsum('ij,ijk->ik',W0,z['field'][j]);fixed=z['pinScapula'];free=np.setdiff1d(np.arange(len(z['field'])),fixed)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={x['id']:x for x in atlas['verified']}
out=[];ws=[];rawOwned=set(map(tuple,X[C]))
for b,fn in [('scapula','FMA13395'),('clavicle','FMA13322')]:
 p=Path('/tmp/atlas0530')/(fn+'.stl');assert H(p.read_bytes())==idx[fn]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();a=rd.GetOutput();v=vtk_to_numpy(a.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a)
 rot=Rotation.from_quat(rig[b]['q']);p=np.array(rig[b]['p'])/S;rest=np.array(rig[b]['rest'])/S;Q=rot.inv().apply(Y-p)+rest
 with nd.Mesh(v,f)as M:
  def dep(x):
   d=np.zeros(len(x));fl=np.zeros(len(x),'i4');s=np.flatnonzero(((x>=v.min(0))&(x<=v.max(0))).all(1));z,_,_,flag,_=M.query(x[s],threads=2);d[s]=np.maximum(-z,0);fl[s]=((flag!=0)&(np.abs(z)>1e-6));return d,fl
  d0,u0=dep(Xs);d1,u1=dep(Q);delta=d1-d0;bad=np.flatnonzero(delta>.1);fw=(W0[bad]*np.isin(j[bad],free)).sum(1)
  q=dict(bone=b,bad=len(bad),maxExtraMm=float(delta.max(initial=0)),unresolved=int((u0|u1).sum()),fixedSupport=int((fw==0).sum()),trueRawOwner=int(sum(tuple(Xs[i]) in rawOwned for i in bad)),cells=np.unique(np.floor((Xs[bad]-z['lo'])/h).astype(int),axis=0).tolist())
  print(q,flush=True);out.append(q)
  for i,ff in zip(bad,fw):ws.append(dict(bone=b,id=int(i),sourceMm=Xs[i].tolist(),extraMm=float(delta[i]),freeSupport=float(ff),support=j[i].tolist(),weights=W0[i].tolist(),cell=np.floor((Xs[i]-z['lo'])/h).astype(int).tolist()))
(D/(sys.argv[3]+'-dense-residual1830.json')).write_text(json.dumps(dict(scope=__doc__,rows=out,witnesses=ws,releaseReady=False),indent=2))
