"""Independent exact-decode candidate checks: visible clavicle source-gap
fixed witnesses, reciprocal fixed-upper samples, and moving-middle point
samples against unchanged upper. Source distances and geometry are
research proxies, not permission to remove anatomically visible bone."""
from pathlib import Path
import json,gzip,numpy as np,hashlib,sys,importlib.util
D=Path('../grid1400');G=Path('../grid0130');S=.00555;tag=sys.argv[1];base='middle-trap-localh2-depth-edges0100';H=lambda b:hashlib.sha256(b).hexdigest()
def get(t,prefix):
 P=D/(t+'-part');q=json.load(open(P/'receipt.json'))
 def rd(k,typ,h):b=(P/(prefix+'-'+k+'.bin')).read_bytes();assert H(b)==q[h];return np.frombuffer(b,typ).reshape(-1,3)
 return rd('source-mm','<f8','sourceMmSHA'),rd('decoded','<f8','decodedSHA')/S,rd('faces','<u4','facesSHA'),q
X,A,F,qa=get(base,'middle');XX,B,FF,qb=get(tag,'middle');assert np.array_equal(X,XX)and np.array_equal(F,FF)
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def depthcheck(ds,da,db,fa,fb,fs,thr=.005):
 reserve=np.maximum(-ds,0);a=np.maximum(-da,0)-reserve;b=np.maximum(-db,0)-reserve;bad=(b>np.maximum(a,thr)+1e-6)
 return dict(points=len(a),uncertain=int((((fa!=0)&(abs(da)>1e-6))|((fb!=0)&(abs(db)>1e-6))|((fs!=0)&(abs(ds)>1e-6))).sum()),worsened=int(bad.sum()),improved=int((b<a-1e-6).sum()),positiveSum=[float(np.maximum(a,0).sum()),float(np.maximum(b,0).sum())],maxExtra=[float(a.max(initial=0)),float(b.max(initial=0))])
a=json.load(gzip.open(G/'source-relative-gap-witnesses0130.json.gz'));a=[v for v in a if v['sourceNearestMuscle']=='v59TrapMiddle'and v['bone']=='clavicle'];P=np.array([v['bonePosedMm']for v in a]);srcD=np.array([v['sourceDistanceMm']for v in a])
with nd.Mesh(A,F)as M:ad,_,_,af,_=M.query(P,threads=4)
with nd.Mesh(B,F)as M:bd,_,_,bf,_=M.query(P,threads=4)
assert len(a)==269;delta=ad-bd
target=dict(points=len(P),sourceDistanceRange=[float(srcD.min()),float(srcD.max())],beforeDistanceQuantiles=np.quantile(ad,[0,.25,.5,.75,1]).tolist(),afterDistanceQuantiles=np.quantile(bd,[0,.25,.5,.75,1]).tolist(),distanceReductionQuantilesMm=np.quantile(delta,[0,.25,.5,.75,1]).tolist(),improved=int((delta>1e-6).sum()),worsened=int((delta< -1e-6).sum()),bonePointNewInside=int(((ad>=0)&(bd<0)).sum()),uncertain=int(((af!=0)|(bf!=0)).sum()))
# Exact same fixed neighbor source reserve sample pack used for LP reciprocal.
z=np.load(G/'shoulder-reciprocal-samples0130.npz');meta=json.load(open(G/'shoulder-reciprocal-samples0130.json'));assert H(z['Q'].tobytes())==meta['posedSampleSHA'] and qa['decodedSHA']==meta['moverBaseSHA']
with nd.Mesh(B,F)as M:d,f,b,fl,_=M.query(z['Q'],threads=4)
fixed=depthcheck(-z['reserve'],z['d0'],d,z['flag'],fl,z['sourceFlag'])
# Independent exact source vertex/edge/centroid sample around every changed H4 face.
moved=np.any(A!=B,axis=1);affected=np.flatnonzero(moved[F].any(1));ids=np.unique(F[affected]);E=np.unique(np.sort(F[affected][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def sample(v):return np.vstack([v[ids],v[F[affected]].mean(1),v[E].mean(1)])
RX,RY0,RY1=[sample(v)for v in (X,A,B)]
up='upper-contact-h3-bidirectional-b0130';U,V,UF,uq=get(up,'trap');UP=D/(up+'-part');u0=np.fromfile(UP/'trap-source-original.bin','<f8').reshape(-1,3);uf0=np.fromfile(UP/'trap-source-faces.bin','<u4').reshape(-1,3);assert H(u0.tobytes())==uq['sourceSHA']and H(uf0.tobytes())==uq['sourceFacesSHA']
with nd.Mesh(u0,uf0)as M:ds,_,_,fs,_=M.query(RX,threads=4)
with nd.Mesh(V,UF)as M:da,_,_,fa,_=M.query(RY0,threads=4);db,_,_,fb,_=M.query(RY1,threads=4)
forward=depthcheck(ds,da,db,fa,fb,fs);forward.update(changedExactVertices=int(moved.sum()),affectedFaces=len(affected))
out=dict(scope=__doc__,candidate=tag,targetClearance=target,reciprocalLocal=fixed,forwardLocal=forward,releaseReady=False);(G/(tag+'-visual-target-proof0130.json')).write_text(json.dumps(out,indent=2));print(out,flush=True)
