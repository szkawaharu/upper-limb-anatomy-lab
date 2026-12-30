"""Typed-array interpolation benchmark inputs. Geometry exact reference
and renderer approximation are separate; no dynamic release claim."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('work1230/results/grid-bench');D.mkdir(parents=True,exist_ok=True);B=Path('work1230/protected');q=np.load(B/'compact-common-partition1200.npz');used=q['used'];src=np.load(B/'conforming-common-fixed1200-diagnostic.npz')['source64'][used]
g=np.load('work1230/results/constrained-neighbor-fixed-8-0.2-300-0.49-0.171200.npz');lo=g['origin'];h=float(g['step']);n=g['sourceShape'];t=(src-lo)/h;i=np.floor(t).astype(int);ok=((i>=0)&(i<n-1)).all(1);j=i[ok];u=t[ok]-j;order=np.argsort(-u,axis=1);uu=np.take_along_axis(u,order,1);w=np.c_[1-uu[:,0],uu[:,0]-uu[:,1],uu[:,1]-uu[:,2],uu[:,2]];j1=j.copy();j1[np.arange(len(j)),order[:,0]]+=1;j2=j1.copy();j2[np.arange(len(j)),order[:,1]]+=1;I=np.stack([np.ravel_multi_index(x.T,tuple(n))for x in [j,j1,j2,j+1]],1).astype('<u4')
files={'active.u32':np.flatnonzero(ok).astype('<u4'),'indices.u32':I,'weights.f64':w.astype('<f8'),'source.f32':q['source'].astype('<f4'),'faces.u32':q['faces'].astype('<u4')}
for mode in ['fixed','slide']:
 a=np.load(f'work1230/results/constrained-neighbor-{mode}-8-0.2-300-0.49-0.171200.npz');assert np.array_equal(a['sourceShape'],n)and np.array_equal(a['origin'],lo);files[mode+'-grid.f64']=a['mapped'].astype('<f8');files[mode+'-expected.f32']=np.fromfile(B/f'compact-common-{mode}1200.f32','<f4')
for f,v in files.items():v.tofile(D/f)
r={'vertices':len(src),'faces':len(q['faces']),'activeVertices':int(ok.sum()),'files':{k:hashlib.sha256(v.tobytes()).hexdigest()for k,v in files.items()}}
(D/'manifest.json').write_text(json.dumps(r,indent=2));print(r['vertices'],r['faces'],r['activeVertices'])
