"""Source face coordinates of actual GH collision witnesses, nearest atlas
landmark diagnostic only (not labeled clinical articular region)."""
import numpy as np,json
from pathlib import Path
P=Path('work0700/results/shoulder-rig-bones');O=Path('work0730/results');S=.00555
sc=np.fromfile(P/'scapula-rest.f32','<f4').reshape(-1,3).astype(float);sf=np.fromfile(P/'scapula-faces.u32','<u4').reshape(-1,3);h=np.fromfile(P/'humerus-rest.f32','<f4').reshape(-1,3).astype(float);hf=np.fromfile(P/'humerus-faces.u32','<u4').reshape(-1,3)
g=json.load(open(O/'rig-grid0730.json'));L={k:np.array(v)for k,v in g['fixture']['landmarks'].items()}
def atlas(v):return np.c_[-v[:,0]/S-14,(v[:,2]-.08)/S-72,(v[:,1]-1.7)/S+1341]
r=json.load(open(O/'gh-stock-grid-exact0730.json'));out=[]
for v in r:
 hits=v['rows'][0]['actualHits']
 if not hits:continue
 i=np.unique([q[0]for q in hits]);j=np.unique([q[1]for q in hits]);x=sc[sf[i]].mean(1);y=h[hf[j]].mean(1)
 names=['GH','AA','AC','PC','TS','AI'];d=np.linalg.norm((x[:,None,:]-np.array([L[k]for k in names])[None,:,:])/S,axis=-1);counts={k:int((np.argmin(d,axis=1)==n).sum())for n,k in enumerate(names)}
 out.append({'plane':v['plane'],'angle':v['angle'],'exactPairs':len(hits),'scapulaFaceCount':len(i),'humerusFaceCount':len(j),'nearestLandmarkCounts':counts,'scapulaSourceAtlasCentroid':atlas(x.mean(0)[None,:])[0].tolist(),'scapulaSourceAtlasBounds':[atlas(x).min(0).tolist(),atlas(x).max(0).tolist()],'humerusSourceAtlasCentroid':atlas(y.mean(0)[None,:])[0].tolist(),'humerusSourceAtlasBounds':[atlas(y).min(0).tolist(),atlas(y).max(0).tolist()]})
(O/'gh-contact-locus0730.json').write_text(json.dumps(out,indent=2))
for v in out:
 if v['angle']in [90,100,120,135,170,180]:print(v['plane'],v['angle'],v['exactPairs'],v['nearestLandmarkCounts'],np.round(v['scapulaSourceAtlasCentroid'],2),np.round(v['humerusSourceAtlasCentroid'],2))
