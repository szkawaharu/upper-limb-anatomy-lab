"""Compare component-preserving topology reduction at exactly current triangle budget.
Never discard tiny source components. Research geometry only; no production pin changes."""
from pathlib import Path as P
import numpy as np,vtk,json,hashlib
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
src=P('recovery1229-0500/test_topology_decimation0500.py').read_text();exec(compile(src[:src.index('results=[]')],'raw topology helper functions','exec'))
OUT=P('recovery1229-0500/component-candidates');OUT.mkdir(exist_ok=True)
def components(V,F):
 E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1)
 G=coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(len(V),len(V))).tocsr();n,lb=connected_components(G,directed=False);assert np.all(lb[F]==lb[F[:,0],None]);out=[]
 for k in range(n):
  ix=np.flatnonzero(lb==k);f=F[lb[F[:,0]]==k];vm=np.full(len(V),-1,int);vm[ix]=np.arange(len(ix));out.append((V[ix],vm[f]))
 return sorted(out,key=lambda x:-len(x[1]))
results=[]
for id in ['v60DeltPost','v60DeltMid','v59TrapUpper','v60PecAbd']:
 r=next(x for x in R['source'][0]['rows']if x['id']==id);b,tr=raw(AT/M[id]);U,I=np.unique(tr.reshape(-1,3),axis=0,return_inverse=True);F=I.reshape(-1,3);V=np.c_[-(U[:,0].astype(float)+14),1.70/scale+U[:,2].astype(float)-1341,U[:,1].astype(float)+72+.08/scale];orig=poly(V,F);G=read(r,'faces','<u4').reshape(-1,3).astype(int);comps=components(V,F);minor=sum(len(f)for v,f in comps[1:]);majorV,majorF=comps[0];target=1-(len(G)-minor)/len(majorF);assert 0<=target<1
 row={'id':id,'sourceTopology':topology(V,F),'sourceComponents':[topology(a,b)for a,b in comps],'minorComponentsUntouched':len(comps)-1,'minorFacesUntouched':minor,'runtimeFaceBudget':len(G),'variants':[]}
 for feat in [30.,45.,80.,180.]:
  dec=vtk.vtkDecimatePro();dec.SetInputData(poly(majorV,majorF));dec.SetTargetReduction(target);dec.PreserveTopologyOn();dec.SplittingOff();dec.BoundaryVertexDeletionOff();dec.SetFeatureAngle(feat);dec.Update();A,B=extract(dec.GetOutput());newMajorTopo=topology(A,B);origMajorTopo=topology(majorV,majorF);vs=[A];fs=[B];offset=len(A)
  for v,f in comps[1:]:vs.append(v);fs.append(f+offset);offset+=len(v)
  S=np.concatenate(vs);T=np.concatenate(fs);new=topology(S,T);origT=row['sourceTopology'];passTopo=all(new[k]==origT[k]for k in ['boundaryEdges','nonManifoldEdges','duplicateFaces','euler','degenerateIndexFaces']) and all(newMajorTopo[k]==origMajorTopo[k]for k in ['boundaryEdges','nonManifoldEdges','duplicateFaces','euler','degenerateIndexFaces']) and len(components(S,T))==len(comps)
  result={'featureAngle':feat,'topology':new,'majorTopology':newMajorTopo,'shapeTopologyExact':passTopo,'faceBudgetDifference':len(T)-len(G),'rawVerticesToCandidateMm':distance(V,poly(S,T)),'candidateVerticesToRawMm':distance(S,orig)}
  if passTopo:
   f=OUT/f'{id}-component-feature{int(feat)}.npz';np.savez_compressed(f,positionsMm=S.astype('<f8'),faces=T.astype('<u4'));result['npzSha']=H(f.read_bytes());result['npzFile']=f.name
  print(id,feat,result,flush=True);row['variants'].append(result)
 results.append(row);(OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':results,'complete':len(results)==4,'releaseReady':False},indent=2))
