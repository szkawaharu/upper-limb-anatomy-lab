"""Augment bone guards with all fixed relevant stock-neighbor sampled points
against the closed lower source chart. Stock meshes are only point queries;
no closed-stock sign assumption. Use zero reserve and strict .005 mm
same-pose depth preservation for muscles (bone .1 source reserve unchanged).
This is not anatomy or full contact-continuum approval."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,time
G=Path('../grid0330');D=Path('../grid1400');P=D/'lower-raw-held135-a171-0300-part';H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;q=json.load(open(P/'receipt.json'))
def rd(path,t,sha):
 b=Path(path).read_bytes();assert H(b)==sha;return np.frombuffer(b,t).reshape(-1,3)
Y=rd(P/'lower-decoded.bin','<f8',q['decodedSHA'])/S;F=rd(P/'lower-faces.bin','<u4',q['facesSHA']);lo=Y.min(0)-.25;hi=Y.max(0)+.25
base=G/'lower-visible-seam-bone-samples-171-0330';BM=json.load(open(base.with_suffix('.json')));B=np.load(base.with_suffix('.npz'));assert BM['moverBaseSHA']==q['decodedSHA']and BM['moverFaceSHA']==q['facesSHA']
parts={key:[B[key]]for key in B.files};meta=list(BM['samples']);ns=json.load(open('../grid0300/lower-broad-neighbors-171-0300.json'));spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(Y,F) as M:
 for n in ns['neighbors']:
  f=n['files'];V=rd(f['positions']['path'],f['positions']['dtype'],f['positions']['hash']).astype(float)/S;K=rd(f['faces']['path'],'<u4',f['faces']['hash']);ii=np.flatnonzero(((V[K].min(1)<=hi)&(V[K].max(1)>=lo)).all(1));I=np.unique(K[ii]);E=np.unique(np.sort(K[ii][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Q=np.vstack([V[I],V[E].mean(1),V[K[ii]].mean(1)]);Q=Q[((Q>=lo)&(Q<=hi)).all(1)]
  if not len(Q):continue
  d,face,bary,flag,_=M.query(Q,threads=4);err=np.max(np.abs(np.linalg.norm(Q-np.einsum('ij,ijk->ik',bary,Y[F[face]]),axis=1)-abs(d)));assert err<1e-8
  for key,v in dict(X=Q,Q=Q,reserve=np.zeros(len(Q)),d0=d,face=face,bary=bary,flag=flag,sourceFlag=np.zeros(len(Q),dtype=B['sourceFlag'].dtype),threshold=np.full(len(Q),.005)).items():parts[key].append(v)
  meta.append(dict(key=n['muscle'],points=len(Q),thresholdMm=.005,sourceSampleSHA=H(Q.tobytes()),poseSampleSHA=H(Q.tobytes()),sourceReserve=0,stockMeshPointQueriesOnly=True));print(n['muscle'],len(Q),'adverse',int((d<-.005).sum()),flush=True)
A={k:np.concatenate(v)for k,v in parts.items()};bad=((A['flag']!=0)&(abs(A['d0'])>1e-6))|((A['sourceFlag']!=0)&(A['reserve']>1e-6))
q0=dict(scope=__doc__,tag=BM['tag'],angle=171,points=len(A['Q']),samples=meta,offsets=np.cumsum([0]+[v['points']for v in meta]).tolist(),sourceSampleSHA=H(A['X'].tobytes()),posedSampleSHA=H(A['Q'].tobytes()),moverBaseSHA=q['decodedSHA'],moverFaceSHA=q['facesSHA'],baselineAdverse=int((np.maximum(-A['d0'],0)-A['reserve']>A['threshold']).sum()),uncertain=int(bad.sum()),releaseReady=False)
name=G/'lower-visible-seam-bidir-samples0330';np.savez_compressed(name.with_suffix('.npz'),**A);name.with_suffix('.json').write_text(json.dumps(q0,indent=2));print(q0['points'],q0['baselineAdverse'],q0['uncertain'],flush=True)
