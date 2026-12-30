"""Source-specific support audit. Compare model's 38 exact scapula-owned
lat points with source rest inferior scapular angle and stock weights.
No source annotation of histological attachment; all current pins held."""
from pathlib import Path
import numpy as np,hashlib,json
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components,dijkstra
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path('research');D=Path('../../work0800/results');OUT=Path('../../work1000/results');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3).astype(float)/S;pin=rd('sourceIndex')[rd('pins')];owner=rd('owners');P38=pin[owner==1];assert len(P38)==38
labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);a,b=E.T;g=coo_matrix((np.r_[le,le],(np.r_[a,b],np.r_[b,a])),shape=(len(X),len(X))).tocsr();n,pa=connected_components(g[P38][:,P38],directed=False)
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));row=next(x for x in atlas['verified']if x['id']=='FMA13395');b=Path('/tmp/atlas0530/FMA13395.stl').read_bytes();assert H(b)==row['sha256'];dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);vb=np.frombuffer(b,dt,count=int(np.frombuffer(b,'<u4',count=1,offset=80)[0]),offset=84)['v'].reshape(-1,3).astype(float);vb=np.c_[-(vb[:,0]+14),1.70/S+vb[:,2]-1341,vb[:,1]+72+.08/S]
# max anatomical inferior point by world Y, exact samples. Topological
# neighborhood of bone apex, not an anatomical annotation.
inf=vb[np.argmin(vb[:,1])];near=vb[vb[:,1]<inf[1]+3.];center=near.mean(0)
d=N(X[P38]-center);z=np.load(D/'v59Lat-stock-map0800.npz');assert z['stockZero'][P38].all()
closest=cKDTree(vb).query(X[P38])[0]
report={'scope':__doc__,'pins':len(P38),'sheetCounts':dict(zip(*[a.tolist()for a in np.unique(labels[P38],return_counts=True)])),'pinGraphComponents':int(n),'pinComponentSizes':np.bincount(pa).tolist(),'sourcePinBoundsMm':[X[P38].min(0).tolist(),X[P38].max(0).tolist()],'scapulaInferiorPointMm':inf.tolist(),'inferior3mmRegionCenterMm':center.tolist(),'distanceToInferiorRegionMm':np.quantile(d,[0,.1,.5,.9,1]).tolist(),'nearSourceScapulaVertexMm':np.quantile(closest,[0,.5,1]).tolist(),'nativeDisplacementMm':np.quantile(N(L[P38]-X[P38]),[0,.1,.5,.9,1]).tolist(),'stockZeroMotionPins':int(z['stockZero'][P38].sum()),'releaseReady':False}
# plot 3 projections source anatomy and candidate pins; arrows not implying
# actual tissue attachment. source sample point cloud for orientation only.
fig,ax=plt.subplots(1,3,figsize=(12,5))
for a,(i,j) in zip(ax,[(0,1),(2,1),(0,2)]):
 a.scatter(X[::10,i],X[::10,j],s=.3,c='#7b1f27',alpha=.25,label='lat source');a.scatter(vb[::7,i],vb[::7,j],s=.3,c='#b39b6d',alpha=.45,label='scapula source');a.scatter(X[P38,i],X[P38,j],s=12,c='dodgerblue',label='model-owned points');a.scatter(inf[i],inf[j],marker='x',s=60,c='black',label='inferior-most atlas vertex');a.set_aspect('equal');a.grid(alpha=.2);a.set_xlabel(['world X mm','world Y mm','world Z mm'][i]);a.set_ylabel(['world X mm','world Y mm','world Z mm'][j])
ax[0].legend(fontsize=7,loc='lower left');fig.suptitle('Atlas proximity audit only; blue points = model supports, not proven attachments');fig.tight_layout();fig.savefig(OUT/'scapular-attachment-audit1000.png',dpi=130);plt.close(fig)
(OUT/'scapular-attachment-audit1000.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
