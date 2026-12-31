"""Read-only geometric source map: inherited fixed points, adverse pose
witnesses and nearest original bone distances. Does not classify/move
anatomical attachment points; only supports an evidence-based review."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,vtk
from vtk.util.numpy_support import vtk_to_numpy
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path('../grid1400');G=Path('../grid2100');P=Path('../grid1500/deltoid-raw');R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(R/'receipt.json'));st=next(x for x in sr['source']if x['id']=='v60DeltAnt');w=np.fromfile(R/'reference'/st['files']['weights']['name'],'<f4');parent=np.fromfile(P/'v60DeltAnt-parent.bin','<u4');X=np.fromfile(P/'v60DeltAnt-rest64.bin','<f8').reshape(-1,3)/S;own=w[parent];assert len(X)==14543
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={r['id']:r for r in atlas['verified']};sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
bone={};dist={}
for k,fn in [('clavicle','FMA13322.stl'),('scapula','FMA13395.stl'),('humerus','FMA23130.stl')]:
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idmap[fn[:-4]]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();a=rd.GetOutput();v=vtk_to_numpy(a.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a);M=nd.Mesh(V,F);d,_,_,fl,_=M.query(X,threads=4);assert not np.any((fl!=0)&(np.abs(d)>1e-6));M.close();bone[k]=V;dist[k]=d
badW=json.load(open('../grid2030/shared-midpost-owner-depth2030.json'))['witnesses'];bad=np.zeros(len(X),bool)
for a in badW:
 if a['muscle']=='v60DeltAnt'and a['group']=='raw'and a['owner']=='clavicle':bad[a['id']]=True
assert bad.sum()==806 and (own[bad]==0).all()
d=np.column_stack([np.abs(dist[k])for k in bone]);close=(d<=2);near=(d<=5);# observational categories only.
fig,axs=plt.subplots(1,3,figsize=(15,6))
for ax,(a,b,title) in zip(axs,[(0,1,'Front projection'),(2,1,'Side projection'),(0,2,'Top projection')]):
 for k,V in bone.items():
  roi=((V>=X.min(0)-20)&(V<=X.max(0)+20)).all(1);v=V[roi];ax.scatter(v[:,a],v[:,b],s=.8,alpha=.14,label=k)
 ax.scatter(X[:,a],X[:,b],s=.6,c='#a13827',alpha=.06,label='all raw source')
 ax.scatter(X[(own==0)&~bad,a],X[(own==0)&~bad,b],s=1.8,c='#bf7944',alpha=.22,label='remaining rigid clavicle group')
 for m,c,l in [(bad&close[:,1],'#7528bb','adverse, scapula within 2 mm'),(bad&~close[:,1]&near.any(1),'#e99a00','adverse, other near bone'),(bad&~near.any(1),'#df1535','adverse, all 3 bones > 5 mm')]:
  ax.scatter(X[m,a],X[m,b],s=4,c=c,alpha=.72,label=l)
 ax.set_aspect('equal');ax.set_title(title);ax.grid(alpha=.2);ax.set_xlabel('atlas mm');ax.set_ylabel('atlas mm')
axs[0].legend(fontsize=7,loc='best',markerscale=2);fig.suptitle('Anterior deltoid source geometry: inherited rigid points, not anatomical classification');fig.tight_layout();fig.savefig(G/'anterior-owner-map2100.jpg',dpi=145)
rows=[]
for name,mask in [('all',np.ones(len(X),bool)),('inherited-clavicle',own==0),('inherited-humerus',own==1),('intermediate',(own>0)&(own<1)),('adverse-inherited-clavicle',bad)]:
 rows.append(dict(group=name,count=int(mask.sum()),within2={k:int(close[mask,i].sum())for i,k in enumerate(bone)},within5={k:int(near[mask,i].sum())for i,k in enumerate(bone)},overlapClavicleScapula2=int((close[mask,0]&close[mask,1]).sum()),anyWithin2=int(close[mask].any(1).sum()),noneWithin5=int((~near[mask].any(1)).sum())))
(G/'anterior-owner-map2100.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2));print(rows)
