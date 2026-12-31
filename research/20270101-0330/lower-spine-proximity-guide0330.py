"""Source-near thoracic-vertebra shape objective only, not new attachments.
The ordinary WebKit broad comparison showed additional exposed T7/T8 pixels
at high elevation. Identify actual material points close to these bones in
the source, and tendency to move away. Keep all source and virtual owner
nodes fixed; no visual hiding, no forced bone penetration, no release."""
from pathlib import Path
import json,numpy as np,hashlib,importlib.util,vtk,sys
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial.transform import Rotation
G=Path('../grid0330');D=Path('../grid1400');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();seed=sys.argv[1]if len(sys.argv)>1 else 'lower-scapula-gap-a0200';angle=171;P=D/(seed+'-part');q=json.load(open(P/'receipt.json'));z=np.load(D/(seed+'.npz'))
def rd(fn,t,h):b=(P/fn).read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,3)
X=rd('lower-source-mm.bin','<f8','sourceMmSHA');Y=rd('lower-decoded.bin','<f8','decodedSHA')/S;F=rd('lower-faces.bin','<u4','facesSHA');n=z['n'];h=float(z['step']);hi=z['lo']+h*(n-1)
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
j,w=weights(np.clip(X,z['lo'],hi),z['lo'],n,h);free=(w*~np.isin(j,z['pinTrunk'])).sum(1);assert np.max(abs(np.einsum('ij,ijk->ik',w,z['field'][j])-Y))<1e-8
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
import re
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={a['id']:a for a in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={a['id']:a['file']for a in mm};rig=next(a['meta']['bones']for a in json.load(open('/tmp/stock-broad0300/receipt.json'))['poses']if a['angle']==angle)
best=np.full(len(X),np.inf);pose=np.full(len(X),np.inf);bone=np.full(len(X),'',dtype='U5');unknown=0
for k in ['T5','T6','T7','T8','T9']:
 f=Path('/tmp/atlas0530')/bones[k];assert H(f.read_bytes())==ix[f.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(f));reader.Update();o=reader.GetOutput();a=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(a[:,0]+14),1.7/S+a[:,2]-1341,a[:,1]+72+.08/S];B=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);assert k not in rig
 sel=np.flatnonzero(((X>=V.min(0)-8)&(X<=V.max(0)+8)).all(1))
 with nd.Mesh(V,B) as M:d,_,_,fl,_=M.query(X[sel],threads=4);dp,_,_,fp,_=M.query(Y[sel],threads=4)
 bad=((fl!=0)&(abs(d)>1e-6))|((fp!=0)&(abs(dp)>1e-6));unknown+=bad.sum();choose=(~bad)&(abs(d)<abs(best[sel]));ii=sel[choose];best[ii]=d[choose];pose[ii]=dp[choose];bone[ii]=k
delta=X-Y;dist=np.linalg.norm(delta,axis=1);inc=pose-best;finite=np.isfinite(best)
for rad in [1,2,4,6,8]:
 eligible=finite&(best>=-.1)&(best<=rad)&(inc>.2)&(dist>.3)&(free>.001)
 print('radius',rad,'points',eligible.sum(),'bones',{k:int((eligible&(bone==k)).sum())for k in ['T5','T6','T7','T8','T9']},'displ',np.quantile(dist[eligible],[0,.5,.95,1]).tolist() if eligible.any()else [],flush=True)
eligible=finite&(best>=-.1)&(best<=4)&(inc>.2)&(dist>.3)&(free>.001)
score=np.where(eligible,(np.minimum(inc,4)/(1+np.maximum(best,0)))*np.minimum(free,1),0);ids=[];seen=set()
for i in np.argsort(-score):
 if score[i]<=0:break
 cell=tuple(np.floor(X[i]/1.5).astype(int))
 if cell in seen:continue
 seen.add(cell);ids.append(i)
 if len(ids)>=180:break
rows=[dict(source=X[i].tolist(),current=Y[i].tolist(),safeDelta=(delta[i]*min(.45/dist[i],1)).tolist(),weight=float(score[i]),sourceBoneDistanceMm=float(best[i]),posedBoneDistanceMm=float(pose[i]),sourceDisplacementMm=float(dist[i]),freeWeight=float(free[i]),bone=str(bone[i]),sourceVertex=int(i))for i in ids]
assert rows
out=dict(scope=__doc__,candidate=seed,angle=angle,rows=rows,sourceNearRadiusMm=4,eligible=int(eligible.sum()),ambiguous=int(unknown),ownerReassignment=False,releaseReady=False)
(G/'lower-spine-proximity-guide0330.json').write_text(json.dumps(out,indent=2));print('guide',len(rows),'bone', {k:sum(v['bone']==k for v in rows) for k in ['T5','T6','T7','T8','T9']},flush=True)
