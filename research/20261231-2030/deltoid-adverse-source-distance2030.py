"""Measure distance to each inherited owner's original closed source bone.
Distinguish exact stock weight==0/1 group from geometric source contact.
No reassignment, new fixed points, or alternative anatomy adoption."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,vtk
from vtk.util.numpy_support import vtk_to_numpy
R=Path('/tmp/stock-component1000');P=Path('../grid1500/deltoid-raw');G=Path('../grid2030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(R/'receipt.json'));atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={r['id']:r for r in atlas['verified']}
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
rows=[];bone={}
for k,fn in [('clavicle','FMA13322.stl'),('scapula','FMA13395.stl'),('humerus','FMA23130.stl')]:
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idmap[fn[:-4]]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();a=rd.GetOutput();v=vtk_to_numpy(a.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a);bone[k]=nd.Mesh(V,F)
witness=json.load(open(G/'shared-midpost-owner-depth2030.json'))['witnesses'];rows=[]
for group in ['raw','virtual']:
 src={a['id']:a['source']for a in witness if a['muscle']=='v60DeltAnt' and a['owner']=='clavicle'and a['group']==group}
 ids=np.array(sorted(src));X=np.array([src[i]for i in ids]);ds={}
 for k in bone:
  d,_,_,fl,_=bone[k].query(X,threads=4);assert not np.any((fl!=0)&(np.abs(d)>1e-6));ds[k]=d
 minD=np.minimum.reduce([np.abs(x)for x in ds.values()])
 row=dict(group=group,count=len(ids),nearOtherSourceBone2mm=int((minD<=2).sum()),withinAny5mm=int((minD<=5).sum()),noneWithin5mm=int((minD>5).sum()),byBone={k:dict(within2=int((np.abs(d)<=2).sum()),within5=int((np.abs(d)<=5).sum()),inside=int((d<0).sum()),rangeMm=[float(d.min()),float(d.max())])for k,d in ds.items()},minAbsQuantiles=np.quantile(minD,[0,.1,.25,.5,.75,.9,1]).tolist());rows.append(row)
 print(row)
for x in bone.values():x.close()
(G/'deltoid-adverse-source-distance2030.json').write_text(json.dumps(dict(scope='Read-only original geometry distances. Not owner or footprint classification.',rows=rows,releaseReady=False),indent=2))
