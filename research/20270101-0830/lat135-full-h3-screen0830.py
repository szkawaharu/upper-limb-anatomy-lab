"""Numerical necessary original owner constraints for full LAT single
H3 active chart (all original source groups preserved as topology).
No source owner reassignment or anatomical/material/contact claim.
Compare fixed and sliding separately; no failed pose used."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,itertools
H=lambda b:hashlib.sha256(b).hexdigest()
s=importlib.util.spec_from_file_location('m','research/20261231-1000/component-material1000.py');m=importlib.util.module_from_spec(s);s.loader.exec_module(m);g=m.p.g;original=g.grp.copy();g.grp=np.zeros_like(original);rows=[]
for ph in itertools.product([0,1],repeat=3):
 for mode in ['fixed','slide']:
  lo,n,node,ix,pin,po,support,V,d,info=m.p.constraint(0,mode,3,ph,135)
  known=np.sum(V*V,axis=0)>1-1e-10;idx=support[known];v=(V.T@d)[known];k=np.zeros(len(node),bool);k[idx]=True;a=np.zeros_like(node);a[idx]=v;occ,bound,proof=m.o.occupancy(g.X0[ix],np.searchsorted(ix,g.F),lo,n,3.)
  cs=np.argwhere(occ);stride=np.array([n[1]*n[2],n[2],1]);start=cs@stride;T=[]
  for p in itertools.permutations(range(3)):
   x=start.copy();v=[x.copy()]
   for i in p:x=x+stride[i];v.append(x.copy())
   T.append(np.stack(v,1))
  T=np.concatenate(T);surf=np.tile(bound[tuple(cs.T)],6);E=np.unique(np.sort(T[:,list(itertools.combinations(range(4),2))].reshape(-1,2),axis=1),axis=0);E=E[k[E].all(1)]
  rat=np.linalg.norm(a[E[:,1]]-a[E[:,0]],axis=1)/np.linalg.norm(node[E[:,1]]-node[E[:,0]],axis=1)
  F=np.unique(np.sort(T[surf][:,list(itertools.combinations(range(4),3))].reshape(-1,3),axis=1),axis=0);F=F[k[F].all(1)];norm=lambda x:np.linalg.norm(x,axis=1);A=norm(np.cross(a[F[:,1]]-a[F[:,0]],a[F[:,2]]-a[F[:,0]]))/norm(np.cross(node[F[:,1]]-node[F[:,0]],node[F[:,2]]-node[F[:,0]]))
  r=dict(phase=ph,mode=mode,**info,retainedCells=int(occ.sum()),surfaceCells=int(bound.sum()),knownMaterialEdges=len(E),edgeFailures=int(((rat<.5-1e-7)|(rat>2+1e-7)).sum()),edgeMin=float(rat.min(initial=2)),edgeMax=float(rat.max(initial=.5)),knownSurfaceFaces=len(F),areaFailures=int(((A<.5-1e-7)|(A>2+1e-7)).sum()),areaMin=float(A.min(initial=2)),areaMax=float(A.max(initial=.5)),releaseReady=False);rows.append(r);print(mode,ph,info['targetResidualMm'],r['edgeFailures'],r['areaFailures'],r['retainedCells'],flush=True)
  Path('research/20270101-0830/lat135-full-h3-screen0830.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
