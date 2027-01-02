"""Conservative canonical-source occupancy, mandatory-node local material
screen at135. Inspect forced edge, surface area and fully forced tetra
inequalities for separate fixed/sliding source masks. No release or true
geometry infeasibility claim; retained mask includes ambiguous cells."""
from pathlib import Path
import importlib.util,numpy as np,json,itertools
sp=importlib.util.spec_from_file_location('mat','research/20261231-1000/component-material1000.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);p=m.p;g=p.g;g.grp=np.zeros_like(g.grp);g.X=np.load('research/20261229-2330/native-lat-source2330.npz')['X'].copy()
src=g.X;raw=np.c_[-src[:,0]-14,src[:,2]-72-.08/g.S,src[:,1]-1.7/g.S+1341].astype('<f4').astype(float);exact=np.c_[-(raw[:,0]+14),1.7/g.S+raw[:,2]-1341,raw[:,1]+72+.08/g.S];assert np.max(np.abs(exact-src))<1e-10
sp=importlib.util.spec_from_file_location('occ','research/20261231-1300/canonical-serratus-occupancy1300.py');oc=importlib.util.module_from_spec(sp);sp.loader.exec_module(oc)
refs=json.load(open('../grid1830/lat-reference-relax1830.json'))['rows'];rows=[];out=Path('../grid1830/lat-occupied-mandatory1830.json')
for h,phase in [(12,(0,0,0)),(8,(0,0,1)),(6,(0,0,0))]:
 lo,n,node,ix,pin,po,support,V,d,info=p.constraint(0,'fixed',h,phase,135);occ,bound,proof=oc.occupancy(raw,g.F,lo,n,h);ia,ib=g.tetra_edges(n);mask=np.tile(occ.ravel(),6);surf=np.tile(bound.ravel(),6)[mask];ia1,ib1=ia[mask],ib[mask];z=np.sort(np.c_[ia1,ib1],axis=1);keep=np.c_[np.ones(len(z),bool),np.diff(z,axis=1)!=0];assert (keep.sum(1)==4).all();tet=z[keep].reshape(-1,4)
 for mode in ['fixed','slide']:
  lo,n,node,ix,pin,po,support,V,d,info=p.constraint(0,mode,h,phase,135);assert info['targetResidualMm']<5e-8
  q=np.sum(V*V,axis=0)>1-1e-10;fix=np.zeros(len(node),bool);fix[support[q]]=True;dest=np.zeros_like(node);dest[support[q]]=(V.T@d)[q]
  A=node[tet];B=dest[tet];M=fix[tet];eBad=fBad=0;edgeN=areaN=0;edgeMin=areaMin=1e10;edgeMax=areaMax=0
  for i,j in itertools.combinations(range(4),2):
   sel=M[:,i]&M[:,j];d0=np.linalg.norm(A[sel,i]-A[sel,j],axis=1);d1=np.linalg.norm(B[sel,i]-B[sel,j],axis=1);r=d1/d0;edgeN+=len(r);eBad+=int(((r<.5-1e-8)|(r>2+1e-8)).sum());edgeMin=min(edgeMin,r.min(initial=1e10));edgeMax=max(edgeMax,r.max(initial=0))
  for i,j,k in itertools.combinations(range(4),3):
   sel=M[:,i]&M[:,j]&M[:,k]&surf;d0=np.linalg.norm(np.cross(A[sel,j]-A[sel,i],A[sel,k]-A[sel,i]),axis=1);d1=np.linalg.norm(np.cross(B[sel,j]-B[sel,i],B[sel,k]-B[sel,i]),axis=1);r=d1/d0;areaN+=len(r);fBad+=int(((r<.5-1e-8)|(r>2+1e-8)).sum());areaMin=min(areaMin,r.min(initial=1e10));areaMax=max(areaMax,r.max(initial=0))
  sel=M.all(1);J=g.J(dest,ia1[sel],ib1[sel],h);full=m.metrics(J,surf[sel])if sel.any()and surf[sel].any()else None
  R=np.array(next(q['bestProperRotation']['matrix']for q in refs if q['mode']==mode and q['h']==h and q['phase']==list(phase)));active=fix[ia].all(1)&fix[ib].all(1);AA=g.J(dest,ia[active],ib[active],h);B0=R.T@AA;ev=np.linalg.eigvalsh(.5*(B0+B0.transpose(0,2,1)))[:,0]
  row=dict(mode=mode,h=h,phase=phase,retainedTets=len(ia1),boundaryTets=int(surf.sum()),knownEdges=edgeN,edgeFailures=eBad,edgeMin=edgeMin,edgeMax=edgeMax,knownBoundaryTriangles=areaN,areaFailures=fBad,areaMin=areaMin,areaMax=areaMax,fullyKnownMaterialTets=int(sel.sum()),fullyKnownMetrics=full,fullyKnownAmbientTets=int(active.sum()),fullyKnownMonoBelowP005=int((ev<.005).sum()),fullyKnownMonoMin=float(ev.min(initial=1)),occupancy=proof);rows.append(row);print({k:v for k,v in row.items()if k!='occupancy'},flush=True);out.write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2)+'\n')
