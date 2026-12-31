"""Necessary global Lipschitz compatibility diagnostic for distinct
anatomical true source owner points on a proposed shared ambient map.
Measured rigid targets and immutable source coordinates; separate
muscles may move independently, so this does not assert clinical
inconsistency. Do not change ownership to force a common map."""
from pathlib import Path
import sys,json,numpy as np,itertools,hashlib
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
D=Path('../grid1500/deltoid-raw');R=Path('/tmp/stock-component1000');G=Path('../grid2030');S=.00555;rawReceipt=json.load(open(D/'receipt.json'));stock=json.load(open(R/'receipt.json'));rig=next(x for x in stock['poses']if x['angle']==135)['meta']['bones']
groups=[]
for k in ['v60DeltAnt','v60DeltMid','v60DeltPost']:
 r=next(x for x in rawReceipt['rows']if x['id']==k);rec=next(x for x in stock['source']if x['id']==k);w=np.fromfile(R/'reference'/rec['files']['weights']['name'],'<f4');par=np.fromfile(D/f'{k}-parent.bin','<u4');X=np.fromfile(D/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;c=np.fromfile(R/'reference'/rec['files']['rest']['name'],'<f4').reshape(-1,3).astype(float)/S
 for o,b in enumerate([r['a'],r['b']]):
  for kind,V,W in [('raw',X,w[par]),('virtual',c,w)]:
   ids=np.flatnonzero(W==o)
   if not len(ids):continue
   x=V[ids];a=rig[b];y=Rotation.from_quat(a['q']).apply(x-np.asarray(a['rest'])/S)+np.asarray(a['p'])/S;groups.append(dict(k=k,b=b,kind=kind,ids=ids,X=x,Y=y))
rows=[]
for a,b in itertools.combinations(groups,2):
 if a['k']==b['k']or a['b']==b['b']:continue
 d,ix=cKDTree(b['X']).query(a['X'],k=min(16,len(b['X'])))
 if d.ndim==1:d=d[:,None];ix=ix[:,None]
 e=np.linalg.norm(a['Y'][:,None,:]-b['Y'][ix],axis=2);rat=e/np.maximum(d,1e-15);bad=rat>2+1e-8;v=np.unravel_index(np.argmax(rat),rat.shape);i,jj=v;j=ix[i,jj];row=dict(A=[a['k'],a['b'],a['kind']],B=[b['k'],b['b'],b['kind']],nearPairCount=int(d.size),violatingGlobalUpper2=int(bad.sum()),minSourceDistanceMm=float(d.min()),maxRatio=float(rat[v]),worstSourceMm=float(d[v]),worstTargetMm=float(e[v]),worstSourceA=a['X'][i].tolist(),worstSourceB=b['X'][j].tolist(),sourceOwnerIdA=int(a['ids'][i]),sourceOwnerIdB=int(b['ids'][j]),releaseReady=False);rows.append(row);print(row['A'],row['B'],'min',round(row['minSourceDistanceMm'],4),'maxratio',round(row['maxRatio'],2),'violations',row['violatingGlobalUpper2'])
(G/'shared-deltoid-owner-pairs2030.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
