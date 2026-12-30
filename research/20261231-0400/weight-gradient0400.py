"""Compare source triangle condition and source weight gradients, and
classify stock lane distortion against the same-source base blend.
Source meshes may be nonmanifold; no clinical attachment claims."""
from pathlib import Path
import numpy as np,json
R=Path('/tmp/stock-trap0330/reference');D=Path('work0400/results');S=.00555;N=lambda v:np.linalg.norm(v,axis=-1);out=[]
for k in ('v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator'):
 X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/f'{k}-weights.bin','<f4');T=X[F];a=T[:,1]-T[:,0];b=T[:,2]-T[:,0];cross=np.cross(a,b);area=N(cross)
 height=area/np.maximum.reduce([N(a),N(b),N(a-b)]);dw1=w[F[:,1]]-w[F[:,0]];dw2=w[F[:,2]]-w[F[:,0]];grad=(dw1[:,None]*np.cross(b,cross)+dw2[:,None]*np.cross(cross,a))/area[:,None]**2
 for ang in (30,60,90):
  bas=np.fromfile(D/f'{k}-linear-{ang}.f32','<f4').reshape(-1,3).astype(float)/S;stock=np.fromfile(R.parent/f'{k}-{ang}.f32','<f4').reshape(-1,3).astype(float)/S
  ratio=lambda Q:N(np.cross(Q[F[:,1]]-Q[F[:,0]],Q[F[:,2]]-Q[F[:,0]]))/area
  r0=ratio(stock);r1=ratio(bas);q=lambda x:np.quantile(x,[0,.1,.5,.9,.99,1]).tolist() if len(x) else []
  row={'muscle':k,'angle':ang,'sourceMinHeightMm':q(height),'allWeightGradientPerMm':q(N(grad)),'groups':{}}
  for name,m in [('stockOnly',((r0<.5)|(r0>2))&((r1>=.5)&(r1<=2))),('baseBad',(r1<.5)|(r1>2)),('bothGood',((r0>=.5)&(r0<=2))&((r1>=.5)&(r1<=2)))]:
   row['groups'][name]={'count':int(m.sum()),'sourceHeightMm':q(height[m]),'weightGradPerMm':q(N(grad)[m]),'faceIDs':np.flatnonzero(m).tolist()if name!='bothGood' else []}
  out.append(row);print(k,ang,[(j,v['count'],np.round(v['sourceHeightMm'],4).tolist(),np.round(v['weightGradPerMm'],4).tolist()) for j,v in row['groups'].items()],flush=True)
(D/'weight-gradient0400.json').write_text(json.dumps(out,indent=2))
