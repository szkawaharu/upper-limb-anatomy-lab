"""Source owner feasibility of a common source-tetra field for anterior,
middle and posterior deltoid. Source weights/true raw+virtual owner
points unchanged. Check common strong support conflicts and exact
barycentric equality rank; no anatomy/clinical attachment reassignment,
material or release claim."""
from pathlib import Path
import numpy as np,json,itertools,sys,hashlib
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix
D=Path('../grid1500/deltoid-raw');R=Path('/tmp/stock-component1000');G=Path('../grid2030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();rawReceipt=json.load(open(D/'receipt.json'));stock=json.load(open(R/'receipt.json'));rig=next(x for x in stock['poses']if x['angle']==135)['meta']['bones'];s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
parts=[]
for k in sys.argv[1].split(','):
 rec=next(x for x in stock['source']if x['id']==k);raw=next(x for x in rawReceipt['rows']if x['id']==k);f=rec['files'];X=np.fromfile(D/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;c=np.fromfile(R/'reference'/f['rest']['name'],'<f4').reshape(-1,3).astype(float)/S;par=np.fromfile(D/f'{k}-parent.bin','<u4');w=np.fromfile(R/'reference'/f['weights']['name'],'<f4');assert raw['sourceExact']and raw['materialOK'];Y=np.r_[X,c];wt=np.r_[w[par],w];parts.append(dict(k=k,raw=X,virtual=c,all=Y,weights=wt,bones=[raw['a'],raw['b']]))
Xall=np.concatenate([p['all']for p in parts]);owners=[]
for p in parts:
 for o,b in enumerate(p['bones']):
  s=p['weights']==o
  if s.any():owners.append((p['k'],b,p['all'][s],int((p['weights'][:len(p['raw'])]==o).sum()),int((p['weights'][len(p['raw']):]==o).sum())))
def rigid(X,b):
 r=rig[b];return Rotation.from_quat(r['q']).apply(X-np.asarray(r['rest'])/S)+np.asarray(r['p'])/S
rows=[]
for h in [16.,12.,8.,6.]:
 for phase in [(0,0,0),(.5,.5,.5)]:
  ph=np.array(phase)*h;lo=np.floor((Xall.min(0)-ph)/h)*h+ph-h;hi=np.ceil((Xall.max(0)-ph)/h)*h+ph+h;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo
  group={};points=[];targets=[];labels=[]
  for k,b,X,rawN,virtN in owners:
   j,w=weights(X,lo,n,h);ss=np.unique(j[w>1e-12]);group.setdefault(b,set()).update(map(int,ss));points.append(X);targets.append(rigid(X,b));labels.append(dict(muscle=k,bone=b,raw=rawN,virtual=virtN,supportNodes=len(ss)))
  overlaps=[];conf=[]
  for b,c in itertools.combinations(group,2):
   ix=np.array(sorted(group[b]&group[c]),int)
   if len(ix):
    e=np.linalg.norm(rigid(node[ix],b)-rigid(node[ix],c),axis=1);overlaps.append(dict(bones=[b,c],nodes=len(ix),maxRigidConflictMm=float(e.max()),medianMm=float(np.median(e))))
  src=np.concatenate(points);Y=np.concatenate(targets);j,w=weights(src,lo,n,h);support=np.unique(j[w>1e-12]);B=np.zeros((len(src),len(support)))
  for k0 in range(4):
   sel=w[:,k0]>1e-12;B[np.flatnonzero(sel),np.searchsorted(support,j[sel,k0])]=w[sel,k0]
  # Small support matrix, use SVD and compare actual equality residual.
  U,Sv,V=np.linalg.svd(B,full_matrices=False);rank=int((Sv>Sv[0]*1e-12).sum());V0=V[:rank];d=(U[:,:rank].T@Y)/Sv[:rank,None];Yfit=V0.T@d;res=np.linalg.norm(B@Yfit-Y,axis=1);rmax=float(res.max());unique=np.sum(V0*V0,axis=0)>1-1e-10;idx=support[unique];target=Yfit[unique];rat=[]
  if len(idx)>1:
   i,jj=np.triu_indices(len(idx),1);ratio=np.linalg.norm(target[i]-target[jj],axis=1)/np.linalg.norm(node[idx[i]]-node[idx[jj]],axis=1);rat=[float(ratio.min()),float(ratio.max())]
  row=dict(h=h,phase=phase,nodes=len(node),ownerPoints=len(src),support=len(support),rank=rank,nullity=len(support)-rank,strongSupportConflicts=overlaps,equalityMaxResidualMm=rmax,equalityRMSMm=float(np.sqrt(np.mean(res**2))),mandatoryNodes=len(idx),mandatoryPairRatios=rat,labels=labels,releaseReady=False);rows.append(row);print(h,phase,'overlap',[(x['bones'],x['nodes'])for x in overlaps],'res',rmax,'rank',rank,'null',len(support)-rank,'rat',rat,flush=True)
(G/('shared-deltoid-owner-subset-'+sys.argv[1].replace(',','-')+'-2030.json')).write_text(json.dumps(dict(scope=__doc__,angle=135,rows=rows,releaseReady=False),indent=2))
