"""Source bone proximity map for future anatomically reviewed attachment
alternatives. No new attachment is installed. Distances and regions are
geometric hypotheses, not measured histological footprints."""
from pathlib import Path
import numpy as np,json,vtk
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
S=.00555;O=Path('work0830/results');A=O/'raw';P=Path('/tmp/gh-composite-stock0830');B=Path('work0700/results/shoulder-rig-bones');N=lambda x:np.linalg.norm(x,axis=-1);out=[];bones={}
for k in ['clavicle','scapula','humerus']:
 X=np.fromfile(B/f'{k}-rest.f32','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(B/f'{k}-faces.u32','<u4').reshape(-1,3);p=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(X,deep=True));p.SetPoints(pt);c=vtk.vtkCellArray();c.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p.SetPolys(c);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(p);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator();bones[k]=(X,F,p,di,loc)
L=json.load(open('work0330/repo/tests/fixtures/shoulder-v076-field-calibration.json'))['landmarks'];L={k:np.array(v)/S for k,v in L.items()}
keys=list(bones);clAxis=L['AC']-L['SC'];huAxis=L['elbow']-L['GH'] if 'elbow'in L else None
print('LANDMARKS',list(L),flush=True)
for k in ['v60DeltAnt','v60DeltMid','v60DeltPost']:
 X=np.fromfile(A/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=np.fromfile(A/f'{k}-faces.bin','<u4').reshape(-1,3);par=np.fromfile(A/f'{k}-parent.bin','<u4');w=np.fromfile(P/'reference'/f'{k}-weights.bin','<f4');n=len(X);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);ds=[];near=[]
 for name,(v,f,p,di,loc)in bones.items():
  d=np.empty(n);closest=np.empty((n,3))
  for i,x in enumerate(X):
   d[i]=di.EvaluateFunction(x);q=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);dist=vtk.reference(0.);loc.FindClosestPoint(x,q,cell,sub,dist);closest[i]=q
  ds.append(d);near.append(closest);d.astype('<f8').tofile(O/f'{k}-{name}-source-signed0830.f64');closest.astype('<f8').tofile(O/f'{k}-{name}-source-nearest0830.f64')
 rows=[]
 for j,name in enumerate(keys):
  d=ds[j];q=near[j];patch=[]
  for threshold in [.1,.5,1.,2.,4.]:
   sel=abs(d)<=threshold
   # raw source proximity components, with separate interior count and nearest-owner.
   e=E[sel[E].all(1)];a,b=e.T if len(e)else (np.array([],int),np.array([],int));M=csr_matrix((np.ones(2*len(e)),(np.r_[a,b],np.r_[b,a])),shape=(n,n));ids=np.flatnonzero(sel);nc,lab=connected_components(M[ids][:,ids],directed=False);cc=[]
   for z in range(nc):
    zz=ids[lab==z];pa=np.unique(par[zz]);row={'count':len(zz),'coarseGroups':len(pa),'oldOriginPinRaw':int((w[par[zz]]==0).sum()),'oldInsertionPinRaw':int((w[par[zz]]==1).sum()),'sourceSignedMinMm':float(d[zz].min()),'sourceSignedMaxMm':float(d[zz].max()),'nearestBoneMeanMm':q[zz].mean(0).tolist(),'boneBBoxMm':[q[zz].min(0).tolist(),q[zz].max(0).tolist()],'vertexIDs':zz.tolist()}
    if name=='clavicle':
     t=(q[zz]-L['SC'])@clAxis/(clAxis@clAxis);row['scToAcFractionMinMax']=[float(t.min()),float(t.max())]
    if name=='humerus':
     row['distanceFromGHMinMaxMm']=[float(N(q[zz]-L['GH']).min()),float(N(q[zz]-L['GH']).max())]
    if name=='scapula':
     row['distanceFromACMinMaxMm']=[float(N(q[zz]-L['AC']).min()),float(N(q[zz]-L['AC']).max())]
    cc.append(row)
   cc.sort(key=lambda x:-x['count'])
   patch.append({'thresholdMm':threshold,'nearCount':int(sel.sum()),'insideBeyond0p1':int((d<-.1).sum()),'nearestOf3Count':int((sel&(np.argmin(abs(np.stack(ds)),axis=0)==j)).sum()),'components':cc})
  rows.append({'bone':name,'patchThresholds':patch});print(k,name,[(x['thresholdMm'],x['nearCount'],[(c['count'],c['oldOriginPinRaw'],c['oldInsertionPinRaw'])for c in x['components'][:3]])for x in patch],flush=True)
 out.append({'muscle':k,'rows':rows})
 (O/'source-patches0830.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},separators=(',',':')))
