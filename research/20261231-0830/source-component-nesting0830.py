"""Audit nonpositive-volume closed source components. Negative signed
orientation can represent a nested cavity, not necessarily invalid source.
No flipping, deletion, fill, or anatomical interpretation performed."""
from pathlib import Path
import numpy as np,json,vtk,subprocess
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from fractions import Fraction as Q
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray,vtk_to_numpy
D=Path('work0330');P=Path('work0830/results/component-mesh');O=Path('work0830/results');W=P/'audit';W.mkdir(exist_ok=True)
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q};exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);cl=ns['classifyQ']
def exact(v):return [tuple(Q.from_float(float(t))for t in x)for x in v]
def poly(V,F=None):
 p=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(V.astype(float),deep=True));p.SetPoints(pt)
 if F is not None:
  e=vtk.vtkCellArray();e.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p.SetPolys(e)
 return p
def enclosed(p,X):
 e=vtk.vtkSelectEnclosedPoints();e.SetTolerance(1e-9);e.CheckSurfaceOn();e.SetSurfaceData(p);e.SetInputData(poly(X));e.Update();a=e.GetOutput().GetPointData().GetArray('SelectedPoints');return vtk_to_numpy(a).astype(bool)
def exact_volume(V,F):
 v=exact(V);origin=v[0];v=[tuple(x-y for x,y in zip(a,origin))for a in v];total=Q(0)
 for i,j,k in F:
  a,b,c=v[i],v[j],v[k];total+=a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])
 return total/6
def contacts(a,b=None):
 tmp=W/'broad.u32';args=[str(D/'strict-broad0330'),str(a['vf']),str(a['ff'])]+(['self',str(tmp)]if b is None else [str(b['vf']),str(b['ff']),str(tmp)]);subprocess.check_output(args,text=True);B=a if b is None else b;av=exact(a['V']);bv=av if b is None else exact(B['V']);out=[]
 for i,j in np.fromfile(tmp,'<u4').reshape(-1,2):
  typ,_=cl([av[x]for x in a['F'][i]],[bv[x]for x in B['F'][j]])
  if typ!='separated':out.append([int(i),int(j),typ])
 return out
rows=[]
for p in sorted(P.glob('*-positions.bin')):
 k=p.name[:-14];V=np.fromfile(p,'<f4').reshape(-1,3);F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);sf=np.fromfile(P/f'{k}-sourceFaceIds.bin','<u4');n=len(V);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);i,j=E.T;M=csr_matrix((np.ones(2*len(i)),(np.r_[i,j],np.r_[j,i])),shape=(n,n));nc,lab=connected_components(M,directed=False);parts=[]
 for z in range(nc):
  ids=np.flatnonzero(lab==z);fi=np.flatnonzero(lab[F[:,0]]==z);assert (lab[F[fi]]==z).all();v=V[ids];f=np.searchsorted(ids,F[fi]).astype('<u4');x=v.astype(float)-v[0];tri=x[f];vol=float(np.sum(np.einsum('ij,ij->i',tri[:,0],np.cross(tri[:,1],tri[:,2])))/6);vf=W/f'{k}-{z}.f32';ff=W/f'{k}-{z}.u32';v.tofile(vf);f.tofile(ff);parts.append({'id':z,'V':v,'F':f,'sourceFaceIds':sf[fi],'vol':vol,'vf':vf,'ff':ff,'lo':v.min(0),'hi':v.max(0)})
 for a in parts:
  if a['vol']>1e-8:continue
  ev=exact_volume(a['V'],a['F']);selfhits=contacts(a);row={'component':a['id'],'faces':len(a['F']),'vertices':len(a['V']),'signedVolumeMm3':float(ev),'exactVolumeNumerator':str(ev.numerator),'exactVolumeDenominator':str(ev.denominator),'affineRankF64':int(np.linalg.matrix_rank(a['V'].astype(float)-a['V'][0])),'selfNonadjacentHits':selfhits,'sourceFaceIDs':a['sourceFaceIds'].tolist(),'positiveComparisons':[]}
  for b in parts:
   if b['vol']<=1e-8 or np.any(a['hi']<b['lo'])or np.any(b['hi']<a['lo']):continue
   hits=contacts(a,b);ps=poly(b['V'],b['F']);assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(ps);q=np.concatenate([a['V'],a['V'][a['F']].astype(float).mean(1)]);inside=enclosed(ps,q)
   row['positiveComparisons'].append({'positiveComponent':b['id'],'positiveVolumeMm3':b['vol'],'sampleCount':len(q),'insideCount':int(inside.sum()),'allInside':bool(inside.all()),'exactTriangleHits':hits,'nestedNoBoundaryContact':bool(inside.all() and not hits)})
  rows.append({'muscle':k,**row});print(k,'component',a['id'],'faces',len(a['F']),'vol',float(ev),'self',len(selfhits),'positive',[(q['positiveComponent'],q['insideCount'],q['sampleCount'],len(q['exactTriangleHits']),q['nestedNoBoundaryContact'])for q in row['positiveComparisons']],flush=True)
  (O/'source-component-nesting0830.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'complete':False,'releaseReady':False},separators=(',',':')))
(O/'source-component-nesting0830.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'complete':True,'releaseReady':False},separators=(',',':')))
