"""Numerical necessary actual135 hard-row controls in nested H3
all-original group0..6 chart. Only effectively determined lattice
nodes are tested on retained material edges/faces/tetra. Does not
prove feasibility, nor exact infeasibility without exact row proof."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,itertools
H=lambda b:hashlib.sha256(b).hexdigest();G=Path('../grid0700');r=Path('research/20270101-0800')
s=importlib.util.spec_from_file_location('m','research/20261231-1000/component-material1000.py');m=importlib.util.module_from_spec(s);s.loader.exec_module(m);g=m.p.g
p=G/'lat135-g0-nested-active0800-scaffold.npz';z=np.load(p);q=json.load(open(p.with_suffix('.json')));assert H(p.read_bytes())==q['fileSHA'];lo=z['lo'];n=z['n'];h=3.;I=z['sourceIndices'];F=np.searchsorted(I,g.F[np.isin(g.F[:,0],I)]);occ,bound,proof=m.o.occupancy(g.X0[I],F,lo,n,h);assert proof['retainedSHA']==q['occupancy']['retainedSHA']
sel=g.grp[g.ids]==0;pin=g.ids[sel];po=g.owners[sel];J,W=g.weights(g.X[pin],lo,n,h);support=np.unique(J[W>1e-14]);B=np.zeros((len(pin),len(support)))
for i,(jj,ww)in enumerate(zip(J,W)):
 for j,w in zip(jj,ww):
  if w>1e-14:B[i,np.searchsorted(support,j)]+=w
U,S,V=np.linalg.svd(B,full_matrices=False);rank=(S>S[0]*1e-11).sum();V=V[:rank];dest=g.X[pin].copy();dest[po==2]=g.transform(dest[po==2],2,g.rigs[135]);d=(U[:,:rank].T@dest)/S[:rank,None];Y=support.copy();err=np.max(abs(B@(V.T@d)-dest));known=np.sum(V*V,axis=0)>1-1e-10;idx=support[known];vals=(V.T@d)[known]
a=np.zeros((int(np.prod(n)),3));a[idx]=vals;k=np.zeros(len(a),bool);k[idx]=True
src=np.indices(tuple(n)).reshape(3,-1).T*h+lo;cells=np.argwhere(occ);stride=np.array([n[1]*n[2],n[2],1]);start=cells@stride
TT=[]
for perm in itertools.permutations(range(3)):
 x=start.copy();v=[x.copy()]
 for i in perm:x=x+stride[i];v.append(x.copy())
 TT.append(np.stack(v,1))
T=np.concatenate(TT);surface=np.tile(bound[tuple(cells.T)],6)
E=np.unique(np.sort(T[:,list(itertools.combinations(range(4),2))].reshape(-1,2),axis=1),axis=0);E=E[k[E].all(1)];rat=np.linalg.norm(a[E[:,1]]-a[E[:,0]],axis=1)/np.linalg.norm(src[E[:,1]]-src[E[:,0]],axis=1)
F=np.unique(np.sort(T[surface][:,list(itertools.combinations(range(4),3))].reshape(-1,3),axis=1),axis=0);F=F[k[F].all(1)];norm=lambda x:np.linalg.norm(x,axis=1);A=norm(np.cross(a[F[:,1]]-a[F[:,0]],a[F[:,2]]-a[F[:,0]]))/norm(np.cross(src[F[:,1]]-src[F[:,0]],src[F[:,2]]-src[F[:,0]]))
t=T[k[T].all(1)];out=dict(scope=__doc__,fieldSeedSHA=q['fileSHA'],ownerEquationRank=int(rank),ownerTargetResidualMm=float(err),knownNodes=len(idx),knownMaterialEdges=len(E),edgeMin=float(rat.min(initial=2)),edgeMax=float(rat.max(initial=.5)),edgeFailures=int(((rat<.5-1e-7)|(rat>2+1e-7)).sum()),knownSurfaceFaces=len(F),areaMin=float(A.min(initial=2)),areaMax=float(A.max(initial=.5)),areaFailures=int(((A<.5-1e-7)|(A>2+1e-7)).sum()),fullyKnownTets=len(t),releaseReady=False);(r/'lat135-h3-known-control0800.json').write_text(json.dumps(out,indent=2));print(out)
