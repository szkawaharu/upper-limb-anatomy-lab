"""Source-relative signed-distance penetration diagnostic on native closed
surfaces. Original pair identity checks remain independently required.
This quantifies actual depth/area rather than interpreting triangle-pair
counts as medical injury, clinical truth, or a release gate."""
from pathlib import Path
import numpy as np,json,hashlib,sys,vtk,time
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
R=Path('research');D=Path('../../work0800/results');OUT=Path('../../work0900/results');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load('../results/serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;G=q['faces'].astype(int);B=q['positionsF32'];nlat=len(L);orig=np.r_[L,B];raw=orig.copy();z=np.load(D/'localarap-risk-revert-40800.npz');raw[z['index']]=z['position'];cur=raw.astype(float)/S;rest=np.r_[X,Y];ff=np.r_[F,G+nlat];labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];lab=np.r_[labels,np.full(len(B),10)];parts={k:ff[(lab[ff]==k).all(1)]for k in [0,7,8,9,10]}
def mk(v,f):
 I=np.unique(f);mp=np.full(len(v),-1,int);mp[I]=np.arange(len(I));p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v[I]),deep=True));p.SetPoints(pts);cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtk(np.arange(0,3*(len(f)+1),3,dtype=np.int64),deep=True),numpy_to_vtk(np.ascontiguousarray(mp[f],dtype=np.int64).ravel(),deep=True));p.SetPolys(cells);ed=vtk.vtkFeatureEdges();ed.SetInputData(p);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0
 t=v[f]-v[I].mean(0);vol=float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6);fn=vtk.vtkImplicitPolyDataDistance();fn.SetInput(p);return fn,closed,vol
def sdist(fn,pts):
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(pts));fn.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(pts),deep=False),u);return vtk_to_numpy(u).copy()
pri={};src={};rows=[];weights={};ids={}
for k,f in parts.items():
 I=np.unique(f);ids[k]=I;area=N(np.cross(rest[f[:,1]]-rest[f[:,0]],rest[f[:,2]]-rest[f[:,0]]))/2;mass=np.bincount(f.ravel(),weights=np.repeat(area/3,3),minlength=len(rest));weights[k]=mass[I]
 a,c,v=mk(rest,f);b,cp,vp=mk(cur,f);src[k]=a;pri[k]=b;rows.append({'part':k,'sourceClosed':c,'priorClosed':cp,'sourceVolumeMm3':v,'priorVolumeMm3':vp});assert c and cp and v>0 and vp>0
pairs=[(7,10),(10,7),(7,0),(0,7),(7,8),(8,7),(7,9),(9,7)]
baseline={}
def depth_stats(d,s,w):
 ex=np.maximum(-d,0)-np.maximum(-s,0);sel=ex>.1
 return {'sampleCount':len(d),'inside':int((d<0).sum()),'extraOver0.1':int(sel.sum()),'extraMaxMm':float(ex.max()),'extraWeightedAreaMm2':float(w[sel].sum()),'extraWeightedDepthMm3':float((w*np.maximum(ex,0)).sum()),'extraP95Mm':float(np.quantile(ex,.95))},ex
for a,b in pairs:
 i=ids[a];s=sdist(src[b],rest[i]);d=sdist(pri[b],cur[i]);m,e=depth_stats(d,s,weights[a]);baseline[(a,b)]=(s,d,e);print('baseline',a,b,m,flush=True)
outfile={'scope':__doc__,'surfaces':rows,'baseline':[{'pair':[a,b],**depth_stats(d,s,weights[a])[0]}for (a,b),(s,d,e)in baseline.items()],'candidates':[],'releaseReady':False}
for tag in sys.argv[1:]:
 p=OUT/tag;q=np.load(p);raw0=orig.copy();raw0[q['index']]=q['position'];v=raw0.astype(float)/S;fn={k:mk(v,f)[0] if (v[f]!=cur[f]).any() else pri[k] for k,f in parts.items()};r=[]
 for a,b in pairs:
  i=ids[a];s,d0,e=baseline[(a,b)];d=sdist(fn[b],v[i]);m,u=depth_stats(d,s,weights[a]);w=weights[a];r.append({'pair':[a,b],**m,'priorExtraAreaMm2':float(w[e>.1].sum()),'priorExtraDepthMm3':float((w*np.maximum(e,0)).sum()),'additionalDepthGT0.1':int(((u-e)>.1).sum()),'improvedDepthGT0.1':int(((e-u)>.1).sum()),'maxExtraVsPriorMm':float((u-e).max())})
  print(tag,a,b,r[-1],flush=True)
 outfile['candidates'].append({'file':tag,'sha':H(p.read_bytes()),'rows':r});(OUT/'material-depth-diagnostic0900.json').write_text(json.dumps(outfile,indent=2))
