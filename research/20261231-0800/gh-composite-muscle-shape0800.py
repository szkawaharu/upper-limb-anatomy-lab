"""Source-verified original all 17 muscle deformation under linked rigid
candidate poses; edge/area diagnostics and whole closed-surface signed
volume are not local material volume or clinical validation."""
from pathlib import Path
import numpy as np,json,re,hashlib
from scipy.spatial.transform import Rotation as R
P=Path('/tmp/gh-composite-stock0800');O=Path('work0800/results');D=P/'reference';S=.00555;N=lambda a:np.linalg.norm(a,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
rec=json.loads((P/'receipt.json').read_text());assert rec['allPassed'];html=Path('work0330/repo/index.html').read_text()
spec={k:(a,b)for k,a,b in re.findall(r"\{id:'(v\d+\w+)',file:'[^']+',bytes:\d+,a:'([^']+)',b:'([^']+)'",html)}
out=[]
for source in rec['source']:
 k=source['id'];X=np.fromfile(D/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(D/f'{k}-faces.bin','<u4').reshape(-1,3);W=np.fromfile(D/f'{k}-weights.bin','<f4');E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
 def volume(v):
  t=v[F]-v[0];return np.sum(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])))/6
 def ratios(v):
  er=N(v[E[:,1]]-v[E[:,0]])/L;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/A;return er,ar
 V0=volume(X)
 for p,a,ax in [(0,90,0),(90,135,0),(90,120,-45)]:
  prefix=f'p{p}-a{a}-ax{ax}'
  Q=np.fromfile(P/f'{k}-{prefix}-stock.f32','<f4').reshape(-1,3).astype(float)/S;e0,a0=ratios(Q);be0=(e0<.5)|(e0>2);ba0=(a0<.5)|(a0>2)
  rows=[]
  for mode in ['stock','compositeSelected']:
   r=next(x for x in rec['poses']if x['angle']==a and x['plane']==p and x['axial']==ax and x['mode']==mode);q=r['meta']['bones'];Y=np.fromfile(P/f'{k}-{r["tag"]}.f32','<f4').reshape(-1,3).astype(float)/S;er,ar=ratios(Y);be=(er<.5)|(er>2);ba=(ar<.5)|(ar>2);pd=[]
   # Legacy 0/1 blend weights independently verify rigid owner locations;
   # multi-owner conditional overrides may differ, so report, not assert.
   for v,owner in zip([0,1],spec[k]):
    b=q.get(owner,{'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]});sel=W==v;expected=R.from_quat(b['q']).apply(X[sel]-np.array(b['rest'])/S)+np.array(b['p'])/S
    pd.append({'owner':owner,'count':int(sel.sum()),'maxMm':float(N(Y[sel]-expected).max(initial=0))})
   rows.append({'mode':mode,'positionsSHA':r['files'][k]['sha'],'edgeBad':int(be.sum()),'areaBad':int(ba.sum()),'newEdges':int((be&~be0).sum()),'newFaces':int((ba&~ba0).sum()),'clearedEdges':int((~be&be0).sum()),'clearedFaces':int((~ba&ba0).sum()),'volumeRatio':float(volume(Y)/V0),'maxMoveMm':float(N(Y-Q).max(initial=0)),'weightEndpointFit':pd})
  out.append({'muscle':k,'angle':a,'plane':p,'axial':ax,'rows':rows})
(O/'gh-composite-muscle-shape0800.json').write_text(json.dumps(out,separators=(',',':')))
for p,a,ax in [(0,90,0),(90,135,0),(90,120,-45)]:
 rows=[r for r in out if r['angle']==a and r['plane']==p and r['axial']==ax];print(p,a,ax,[(mode,sum(q['edgeBad']+q['areaBad']for r in rows for q in r['rows']if q['mode']==mode),sum(q['newEdges']+q['newFaces']for r in rows for q in r['rows']if q['mode']==mode))for mode in ['stock','compositeSelected']],flush=True)
 if a==135:
  for r in rows:print(r['muscle'],[(q['mode'],q['edgeBad']+q['areaBad'],round(q['volumeRatio'],4),round(q['maxMoveMm'],2))for q in r['rows']])
