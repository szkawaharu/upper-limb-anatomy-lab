"""Determine whether remaining middle-trapezius clavicle-depth sample
failures are on actual inherited scapular pins or only sufficient
strong owner-node locks. No owner change or anatomy claim."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util
import vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial.transform import Rotation
def load(n,p):s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
t=load('t','research/20261231-1400/trap-grid-screen1400.py');nd=load('nd','research/20261231-1330/native-depth1330.py');g=t.g;D=t.D;S=t.S;H=t.H;P=D/'neighbor-raw1430';R=Path('/tmp/stock-component1000');tag=sys.argv[1];z=np.load(D/(tag+'.npz'));k='v59TrapMiddle';X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);par=np.fromfile(P/f'{k}-parent.bin','<u4');w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');owner=w[par]==1;E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);pts=np.concatenate([X,X[E].mean(1),X[F].mean(1)]);true=np.r_[owner,owner[E].all(1),owner[F].all(1)];j,wg=g.weights(pts,z['lo'],z['n'],float(z['step']));fixed=np.isin(j,z['pinScapula'])|(wg<=1e-12);allFixed=fixed.all(1);v=np.einsum('ij,ijk->ik',wg,z['field'][j]);r=json.load(open(R/'receipt.json'));rig=next(x for x in r['poses']if x['angle']==60)['meta']['bones']['clavicle'];rot=Rotation.from_quat(rig['q']);local=rot.inv().apply(v-np.array(rig['p'])/S)+np.array(rig['rest'])/S
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));fn=Path('/tmp/atlas0530/FMA13322.stl');assert H(fn.read_bytes())==next(x['sha256']for x in atlas['verified']if x['id']=='FMA13322');rd=vtk.vtkSTLReader();rd.SetFileName(str(fn));rd.Update();q=rd.GetOutput();V=vtk_to_numpy(q.GetPoints().GetData()).astype(float);V=np.c_[-(V[:,0]+14),1.70/S+V[:,2]-1341,V[:,1]+72+.08/S];Fb=vtk_to_numpy(q.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(q)
lo=V.min(0);hi=V.max(0)
with nd.Mesh(V,Fb)as mesh:
 def depth(p):
  i=np.flatnonzero(((p>=lo)&(p<=hi)).all(1));d=np.zeros(len(p));u=np.zeros(len(p),bool)
  if len(i):dist,fi,bc,flag,wi=mesh.query(p[i],threads=2);d[i]=np.maximum(-dist,0);u[i]=(flag!=0)&(abs(dist)>1e-6)
  return d,u
 d0,u=depth(pts);d1,vv=depth(local);assert not(u|vv).any()
diff=d1-d0;bad=diff>.1;rows=[]
for lab,mask in [('actualRawOwnerVertex',np.r_[owner,np.zeros(len(E)+len(F),bool)]),('allRawOwnerSamples',true),('strongFixedChartSupport',allFixed),('fixedSupportNotActualOwner',allFixed&~true),('freeChartSupport',~allFixed)]:
 q={'class':lab,'samples':int(mask.sum()),'bad':int((mask&bad).sum()),'maxAdverseMm':float(diff[mask].max(initial=0))};rows.append(q)
print(tag,int(bad.sum()),rows,flush=True);(D/(tag+'-clavicle-witness1430.json')).write_text(json.dumps({'scope':__doc__,'mode':tag,'bad':int(bad.sum()),'rows':rows,'actualRawOwnerVertexWitnesses':[{'id':int(i),'additionalDepthMm':float(diff[i]),'sourcePointMm':X[i].tolist()}for i in np.flatnonzero(bad[:len(X)]&owner)],'releaseReady':False},indent=2))
