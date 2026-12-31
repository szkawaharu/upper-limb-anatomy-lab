"""Inherit existing stock lower-trapezius model attachment ownership.
Two diagnostic approaches on identical raw atlas geometry: exact parent
attributes, and distance-weighted local interpolation of non-owner
attributes with inherited hard trunk owner pins. No new scapular owner
is invented; not a clinical attachment or release assertion."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
G=Path('../grid0200');P=G/'lower-raw';R=Path('/tmp/stock-midpoint0030/reference');k='v59TrapLower';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
raw=np.fromfile(P/(k+'-rest64.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);parent=np.fromfile(P/(k+'-parent.bin'),'<u4');coarse=np.fromfile(R/(k+'-rest.bin'),'<f4').reshape(-1,3).astype(float)
assert len(raw)==len(parent) and parent.max()<len(coarse)
orig={v:np.fromfile(R/(k+'-'+v+'.bin'),'<f4')for v in ['weights','lane','material']}
assert all(len(a)==len(coarse)for a in orig.values())
owner0=orig['weights'][parent]==0;owner1=orig['weights'][parent]==1
def topo(f):
 e=f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2);v,inv,c=np.unique(np.sort(e,axis=1),axis=0,return_inverse=True,return_counts=True);bal=np.bincount(inv,weights=np.where(e[:,0]<e[:,1],1,-1));return dict(edgeCounts={str(int(k)):int((c==k).sum())for k in np.unique(c)},directedImbalances=int((bal!=0).sum()))
t=topo(F);assert t['edgeCounts']=={'2':104391} and t['directedImbalances']==0,t
# 12 nearest coarse vertices, positive normalized Gaussian weights; exact
# inherited owner identities do not follow interpolation.
dist,ix=cKDTree(coarse/S).query(raw/S,k=12);coef=np.exp(-.5*(dist/1.15)**2);coef/=coef.sum(1)[:,None]
out=[]
for mode in ['parent','smooth']:
 a={}
 for n,v in orig.items():
  x=v[parent].copy()if mode=='parent'else np.einsum('ij,ij->i',coef,v[ix]).astype('<f4')
  if n=='weights':
   x[owner0]=0;x[owner1]=1;non=~(owner0|owner1);x[non]=np.clip(x[non],1e-6,1-1e-6)
   assert np.array_equal(x==0,owner0)and np.array_equal(x==1,owner1)
  a[n]=x.astype('<f4')
 for n,v in a.items():v.tofile(G/f'lower-{mode}-{n}.f32')
 out.append(dict(mode=mode,attributeSHA={n:H(v.tobytes())for n,v in a.items()},weightsQuantiles=np.quantile(a['weights'],[0,.25,.5,.75,.95,1]).tolist(),rawTrunkOwnerCount=int(owner0.sum()),rawScapulaOwnerCount=int(owner1.sum()),maxWeightDifferenceVsParent=float(np.max(abs(a['weights']-orig['weights'][parent])))))
rec=dict(scope=__doc__,rawVertices=len(raw),rawFaces=len(F),sourceTopology=t,rawSourceWorldSHA=H(raw.tobytes()),rawFacesSHA=H(F.tobytes()),parentSHA=H(parent.tobytes()),maxNearestDistanceMm=float(dist[:,0].max()),parentWeightQuantiles=np.quantile(orig['weights'][parent],[0,.25,.5,.75,.95,1]).tolist(),rows=out,releaseReady=False)
(G/'lower-raw-attributes0200.json').write_text(json.dumps(rec,indent=2));print(rec)
