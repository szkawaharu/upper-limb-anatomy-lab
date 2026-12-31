"""Numerical necessary local checks for forced common-grid control nodes.
Pin row-space test identifies effectively determined nodes; check all
material tetra edges/face areas whose nodes are fixed and full fixed
tetra gradients. Numerical screening, not exact pin-row infeasibility
proof and not a release claim. True source owner equations unchanged."""
import importlib.util,numpy as np,json,sys,itertools
from pathlib import Path
sp=importlib.util.spec_from_file_location('mat','research/20261231-1000/component-material1000.py');mat=importlib.util.module_from_spec(sp);sp.loader.exec_module(mat);p=mat.p;g=p.g;g.grp=np.zeros_like(g.grp);rows=[]
for h,phase in [(12,(0,0,0)),(16,(1,1,0)),(8,(0,0,1)),(8,(0,0,0)),(12,(0,1,1)),(10,(0,1,0)),(10,(1,1,1))]:
 lo,n,node,ix,pin,po,support,V,d,info=p.constraint(0,'fixed',h,phase,135);occ,bound,pr=mat.o.occupancy(g.X0,g.F,lo,n,h);ia,ib=g.tetra_edges(n);a=np.tile(occ.ravel(),6);surf=np.tile(bound.ravel(),6)[a];ia,ib=ia[a],ib[a];z=np.sort(np.c_[ia,ib],axis=1);keep=np.c_[np.ones(len(z),bool),np.diff(z,axis=1)!=0];assert (keep.sum(1)==4).all();tet=z[keep].reshape(-1,4)
 for mode in ['fixed','slide']:
  lo,n,node,ix,pin,po,support,V,d,info=p.constraint(0,mode,h,phase,135);assert info['targetResidualMm']<5e-8
  q=np.sum(V*V,axis=0)>1-1e-10;fix=np.zeros(len(node),bool);fix[support[q]]=True;dest=np.zeros_like(node);dest[support[q]]=(V.T@d)[q]
  X=node[tet];Y=dest[tet];M=fix[tet];eBad=fBad=0;edgeN=areaN=0;edgeMin=areaMin=1e10;edgeMax=areaMax=0
  for i,j in itertools.combinations(range(4),2):
   s=M[:,i]&M[:,j];d0=np.linalg.norm(X[s,i]-X[s,j],axis=1);d1=np.linalg.norm(Y[s,i]-Y[s,j],axis=1);r=d1/d0;edgeN+=len(r);eBad+=int(((r<.5-1e-8)|(r>2+1e-8)).sum());edgeMin=min(edgeMin,r.min(initial=1e10));edgeMax=max(edgeMax,r.max(initial=0))
  for i,j,k in itertools.combinations(range(4),3):
   s=M[:,i]&M[:,j]&M[:,k]&surf
   d0=np.linalg.norm(np.cross(X[s,j]-X[s,i],X[s,k]-X[s,i]),axis=1);d1=np.linalg.norm(np.cross(Y[s,j]-Y[s,i],Y[s,k]-Y[s,i]),axis=1);r=d1/d0;areaN+=len(r);fBad+=int(((r<.5-1e-8)|(r>2+1e-8)).sum());areaMin=min(areaMin,r.min(initial=1e10));areaMax=max(areaMax,r.max(initial=0))
  s=M.all(1);J=g.J(dest,ia[s],ib[s],h);full=mat.metrics(J,surf[s])if s.any()and surf[s].any()else None
  row={'h':h,'phase':phase,'mode':mode,'knownTetraEdges':edgeN,'edgeFailures':eBad,'edgeMin':float(edgeMin),'edgeMax':float(edgeMax),'knownBoundaryTriangles':areaN,'areaFailures':fBad,'areaMin':float(areaMin),'areaMax':float(areaMax),'fullyKnownMaterialTets':int(s.sum()),'fullyKnownMetrics':full};rows.append(row);print(row,flush=True)
Path('../grid0700/common-mandatory-screen135-0700.json').write_text(json.dumps({'scope':__doc__,'rows':rows},indent=2))
