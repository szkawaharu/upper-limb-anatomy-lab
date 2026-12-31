"""Read-only provenance sensitivity of the anterior-deltoid model owner
obstruction. Compare all inherited raw clavicle-weight1 points against
nested source point-to-clavicle-surface proximity subsets ≤2/5/10mm.
These subsets are diagnostic only, NOT new attachment labels, pin masks,
or permission to move points. They can localize whether an obstruction is
caused by near-source points or broad synthetic rigid proxies."""
from pathlib import Path
s=Path('research/20261231-1500/rig-owner-axial-necessary1500.py').read_text();a=s.index("rows=[];modes=");b=s.index("with nd.Mesh(V,F)as mesh:",a)
s=s[:a]+"""
# Source owner distance, independently measured on original immutable
# clavicle surface, never using posed overlap to choose a subset.
cl=Path('/tmp/atlas0530/FMA13322.stl');assert H(cl.read_bytes())==next(x['sha256']for x in atlas['verified']if x['id']=='FMA13322')
rd2=vtk.vtkSTLReader();rd2.SetFileName(str(cl));rd2.Update();q=rd2.GetOutput();Vc=vtk_to_numpy(q.GetPoints().GetData()).astype(float);Vc=np.c_[-(Vc[:,0]+14),1.70/S+Vc[:,2]-1341,Vc[:,1]+72+.08/S];Fc=vtk_to_numpy(q.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(q)
with nd.Mesh(Vc,Fc)as clmesh:
 dc,_,_,fl,_=clmesh.query(X,threads=2);assert not(((fl!=0)&(np.abs(dc)>1e-6)).any())
mask={'allInherited':np.ones(len(X),bool),'sourceWithin2Mm':np.abs(dc)<=2,'sourceWithin5Mm':np.abs(dc)<=5,'sourceWithin10Mm':np.abs(dc)<=10}
for k,m in mask.items():assert m.any();print(k,int(m.sum()),flush=True)
rows=[];modes=['stock','sourceNormalSpline','sourcePatchPivot','fixedMarker-fixed-scapula','fixedMarker-1.0']
"""+s[b:]
a=s.index("  def sample(theta,width):");s=s[:a]+"""
  def sample(theta,width):
   p0=Rot.from_rotvec(-np.deg2rad(theta)*axis).apply(y)+gh;d,f,bc,flag,wind=mesh.query(p0,threads=2);extra=np.maximum(-d,0)-reserve;chord=2*rad*np.sin(np.deg2rad(width/4));valid=(flag==0)&(d<0)
   slack=np.where(valid,extra-.1-chord-1e-5,-np.inf);out={}
   for name,sel in mask.items():
    v=np.where(sel,slack,-np.inf);j=int(np.argmax(v));q={'centerDeg':theta,'intervalDeg':width,'certifiedBlocked':bool(v[j]>0),'rawId':int(ids[j]),'boundSlackMm':float(v[j])if np.isfinite(v[j])else None,'sampleAdverseCount':int((sel&(extra>.1)).sum()),'sampleMaxExtraMm':float(extra[sel].max(initial=0)),'unresolvedQueries':int((sel&(flag!=0)&(np.abs(d)>1e-6)).sum())}
    if q['certifiedBlocked']:q['witnessSourceClavicleAbsMm']=float(abs(dc[j]));q['witnessMidpointExtraMm']=float(extra[j]);q['witnessVTKMidpointDepthMm']=float(di.EvaluateFunction(p0[j]));assert abs(q['witnessVTKMidpointDepthMm']-d[j])<1e-6
    out[name]=q
   return out
  mids=[sample(i*5+2.5,5.)for i in range(72)]
  summary=[]
  for name in mask:
   q=[x[name]for x in mids];blocked=sum(x['intervalDeg']for x in q if x['certifiedBlocked']);free=[x for x in q if x['sampleAdverseCount']==0 and x['unresolvedQueries']==0]
   summary.append({'subset':name,'sourceCount':int(mask[name].sum()),'blockedDegAt5DegIntervals':blocked,'full360ExcludedAt5Deg':blocked==360,'minimumSampleAdverseCount':min(x['sampleAdverseCount']for x in q),'minSampleMaxExtraMm':min(x['sampleMaxExtraMm']for x in q),'exampleZeroAdverseAxialDeg':free[0]['centerDeg']if free else None,'minimumBoundSlackMm':min([x['boundSlackMm']for x in q if x['certifiedBlocked']]or[0]),'intervals':q})
  rows.append({'angle':angle,'mode':mode,'subsets':summary,'releaseReady':False});print(angle,mode,[(v['subset'],v['blockedDegAt5DegIntervals'],v['minimumSampleAdverseCount'])for v in summary],flush=True)
  (D/'rig-owner-proxy-screen1500.json').write_text(json.dumps({'scope':'Read-only nested original owner proximity diagnostics; no actual pin reassignment','originalRawCount':len(ids),'sourceClavicleSHA':H(cl.read_bytes()),'sourceClavicleQuantilesAbsMm':np.quantile(abs(dc),[0,.1,.5,.9,1]).tolist(),'rows':rows,'complete':len(rows)==20,'seconds':time.time()-ts,'releaseReady':False},separators=(',',':')))
"""
exec(compile(s,'owner-proxy-sensitivity','exec'))
