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
witness=json.load(open(G/'shared-midpost-owner-depth2030.json'))['witnesses']
for k in ['v60DeltAnt','v60DeltMid','v60DeltPost']:
 st=next(x for x in sr['source']if x['id']==k);w=np.fromfile(R/'reference'/st['files']['weights']['name'],'<f4');p=np.fromfile(P/f'{k}-parent.bin','<u4');X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;c=np.fromfile(R/'reference'/st['files']['rest']['name'],'<f4').reshape(-1,3).astype(float)/S
 for group,x,weight in [('raw',X,w[p]),('virtual',c,w)]:
  for o,owner in [(0,'clavicle'if k=='v60DeltAnt'else'scapula'),(1,'humerus')]:
   ids=np.flatnonzero(weight==o)
   if not len(ids):continue
   d,_,_,fl,_=bone[owner].query(x[ids],threads=4);assert not np.any((fl!=0)&(np.abs(d)>1e-6));badIDs={a['id']for a in witness if a['muscle']==k and a['group']==group and a['owner']==owner};b=np.isin(ids,list(badIDs))
   def measure(a):
    return dict(count=len(a),inside=int((a<0).sum()),within0_5=int((abs(a)<=.5).sum()),within1=int((abs(a)<=1).sum()),within2=int((abs(a)<=2).sum()),outside5=int((a>5).sum()),outside10=int((a>10).sum()),quantileSignedMm=np.quantile(a,[0,.1,.25,.5,.75,.9,1]).tolist()if len(a)else [])
   rows.append(dict(muscle=k,group=group,owner=owner,all=measure(d),fixedAdverse=measure(d[b])))
for x in bone.values():x.close()
out=dict(scope=__doc__,rows=rows,releaseReady=False);(G/'deltoid-owner-distance2030.json').write_text(json.dumps(out,indent=2));print([r for r in rows if r['muscle']=='v60DeltAnt'])
