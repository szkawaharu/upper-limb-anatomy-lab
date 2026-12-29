"""Source overlap diagnosis for three subdivisions of pectoralis major.
Use independently conforming closed main components, preserve original data and
pins. Quadrature estimates only; no disjoint partition or anatomy claim."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
O=P('test-results/v077-pec-source-overlap1200');O.mkdir(parents=True,exist_ok=True)
A=next(x.parent for x in P('/tmp/pecraw1130').rglob('receipt.json'));names=['v60PecStern','v60PecAbd','v60PecClav'];data={}
for k in names:
 q=np.load(A/k/'source-raw-and-lift.npz')
 if k=='v60PecAbd':t=np.load(A/k/'component0-exact-tets.npz');major=np.arange(len(q['positionsMm']))
 else:t=np.load(next(P('/tmp/'+('stern'if k=='v60PecStern'else'clav')+'-tets1130').rglob('quality-exact-tets.npz')));major=t['rawMajorIndices']
 W=t['nodesMm'];I=t['boundaryIndices'];E=t['elements'];V=W[I];mp=np.full(len(q['positionsMm']),-1,int);mp[major]=np.arange(len(major));F=mp[q['faces'][np.isin(q['faces'],major).all(1)]]
 assert (F>=0).all();pin0=q['rawFixed0'][major];pin1=q['rawFixed1'][major];assert np.array_equal(V[pin0|pin1],q['positionsMm'][major][pin0|pin1])
 points=vtk.vtkPoints();points.SetData(numpy_to_vtk(V,deep=True));faces=vtk.vtkCellArray()
 for t0 in F:faces.InsertNextCell(3);[faces.InsertCellPoint(int(i))for i in t0]
 poly=vtk.vtkPolyData();poly.SetPoints(points);poly.SetPolys(faces);assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(poly)
 dist=vtk.vtkImplicitPolyDataDistance();dist.SetInput(poly)
 data[k]={'W':W,'E':E,'V':V,'F':F,'poly':poly,'dist':dist,'vol':t['restVolume'],'pin0':pin0,'pin1':pin1}
def classify(x,z):
 pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(x),deep=True));pd=vtk.vtkPolyData();pd.SetPoints(pts)
 s=vtk.vtkSelectEnclosedPoints();s.SetInputData(pd);s.SetSurfaceData(z['poly']);s.SetTolerance(1e-8);s.CheckSurfaceOn();s.Update()
 y=vtk_to_numpy(s.GetOutput().GetPointData().GetArray('SelectedPoints')).astype(bool)
 return y
def inside_fast(x,z):
 V=z['V'];lo=V.min(0);hi=V.max(0);ids=np.flatnonzero(((x>=lo)&(x<=hi)).all(1));result=np.zeros(len(x),bool);result[ids]=classify(x[ids],z)
 # Independent signed-distance check on a deterministic interior/exterior subsample.
 rng=np.random.default_rng(1200);ii=ids[rng.choice(len(ids),min(1000,len(ids)),replace=False)]if len(ids)else np.empty(0,int);sd=np.array([z['dist'].EvaluateFunction(x[i])for i in ii]);far=abs(sd)>1e-6;dis=int((result[ii][far]!=(sd[far]<0)).sum())
 return result,{'signedSamples':len(ii),'farFromSurface':int(far.sum()),'signedDisagreements':dis}
rows=[];alpha=.5854101966249685;beta=.1381966011250105;B=np.full((4,4),beta);np.fill_diagonal(B,alpha)
for a in names:
 x=data[a];T=x['W'][x['E']];cent=T.mean(1);quad=np.einsum('nvi,kv->nki',T,B);w=x['vol']
 for b in names:
  if a==b:continue
  y=data[b];inside,cc=inside_fast(cent,y);iq,qq=inside_fast(quad.reshape(-1,3),y);iq=iq.reshape(-1,4);origin,oo=inside_fast(x['V'][x['pin0']],y);insert,io=inside_fast(x['V'][x['pin1']],y)
  row={'source':a,'other':b,'sourceVolumeMm3':float(w.sum()),'centroidOverlapEstimateMm3':float(w[inside].sum()),'fourPointOverlapEstimateMm3':float(w@iq.mean(1)),'fourPointVolumeFraction':float((w@iq.mean(1))/w.sum()),'tetSamplesMixed':int(((iq.sum(1)>0)&(iq.sum(1)<4)).sum()),'fixedOriginInsideOther':int(origin.sum()),'fixedOriginTotal':len(origin),'fixedInsertionInsideOther':int(insert.sum()),'fixedInsertionTotal':len(insert),'independentCentroid':cc,'independentFourPoint':qq,'independentOrigin':oo,'independentInsertion':io};rows.append(row);print('SOURCE_OVERLAP',json.dumps(row),flush=True)
  (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
