"""Exact parent pair ledger-driven patch diagnosis. Separating-axis
minimum displacement is a local numeric proxy, not anatomical judgment.
Map crossed child triangles to immutable source parent/owner chart."""
from pathlib import Path
import json,gzip,numpy as np,hashlib,sys
from collections import Counter
D=Path('../grid1400');R=Path('/tmp/stock-component1000');G=Path('../grid1900');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
seed=sys.argv[1];P=D/(seed+'-part');O=D/(seed+'-parts');q=json.load(open(P/'receipt.json'));X=np.fromfile(P/'middle-source-mm.bin','<f8').reshape(-1,3);Y=np.fromfile(P/'middle-decoded.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/'middle-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(P/'middle-parents.bin','<u4');assert H(X.tobytes())==q['sourceMmSHA']and H((P/'middle-decoded.bin').read_bytes())==q['decodedSHA']and H(F.tobytes())==q['facesSHA']
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);z=np.load(D/(seed+'.npz'));fixed=z['pinScapula']
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
js,ws=weights(X,z['lo'],z['n'],float(z['step']));frees=(ws*~np.isin(js,fixed)).sum(1)
rows=[];targets=[]
for p in O.glob('v59TrapMiddle--*-ledger.json.gz'):
 k=p.name.split('--')[1].split('-ledger')[0];led=json.load(gzip.open(p));assert led['positionASHA']==q['decodedSHA']and led['unresolved']==0
 if not led['witnesses']:continue
 if k=='v59TrapUpper':
  bpath=O/'v59TrapUpper-decoded.bin';fpath=O/'v59TrapUpper-faces.bin';pb=np.fromfile(O/'v59TrapUpper-parents.bin','<u4');dtype='<f8'
 else:
  rec=next(x for x in sr['source']if x['id']==k);bpath=R/pose['files'][k]['name'];fpath=R/'reference'/rec['files']['faces']['name'];dtype='<f4';pb=np.arange(fpath.stat().st_size//12,dtype=np.uint32)
 assert H(bpath.read_bytes())==led['positionBSHA']and H(fpath.read_bytes())==led['faceBSHA'];V=np.fromfile(bpath,dtype).reshape(-1,3).astype(float)/S;FB=np.fromfile(fpath,'<u4').reshape(-1,3)
 keys=np.array([(x['parentA']<<32)|x['parentB']for x in led['witnesses']],np.uint64);pairs=np.fromfile(O/(p.name.replace('-ledger.json.gz','-pairs.u32')),'<u4').reshape(-1,2);key=(pa[pairs[:,0]].astype(np.uint64)<<np.uint64(32))|pb[pairs[:,1]].astype(np.uint64);ok=np.isin(key,keys);pairs=pairs[ok];key=key[ok]
 a=Y[F[pairs[:,0]]];b=V[FB[pairs[:,1]]];ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);ax=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1);n=np.linalg.norm(ax,axis=2);valid=n>1e-13;ax/=np.maximum(n[:,:,None],1e-13)
 ap=np.einsum('nvc,nkc->nvk',a,ax);bp=np.einsum('nvc,nkc->nvk',b,ax);v=np.where(np.c_[valid,valid],np.c_[ap.max(1)-bp.min(1),bp.max(1)-ap.min(1)],np.inf);r=np.arange(len(a));i=v.argmin(1);depth=v[r,i];K=ax.shape[1];direction=ax[r,i%K]*np.where(i<K,1.,-1.)[:,None];lower=np.einsum('nvc,nc->nv',b,direction).min(1)
 # Every child of an existing crossed original parent pair is retained
 # for targeted separation; sum of exact parent identities is separate.
 uniq=np.unique(key);voxel={};dist=[]
 for kk in uniq:
  ix=np.flatnonzero(key==kk);p0=int(kk>>np.uint64(32));p1=int(kk&np.uint64(0xffffffff));id=ix[np.argmax(depth[ix])];mm=X[F[pairs[id,0]]].mean(0);cell=np.floor((mm-z['lo'])/8).astype(int)
  d=float(depth[ix].max(initial=0));dist.append(d);support=float(frees[F[pairs[ix,0]]].min());j=np.unique(js[F[pairs[ix,0]]]);fo=int((~np.isin(j,fixed)).sum())
  item=dict(neighbor=k,parentA=p0,parentB=p1,childPairs=len(ix),maxMinAxisOverlapMm=d,minVertexFreeSupport=support,freeNodeCount=fo,sourceCenterMm=mm.tolist(),sourceCell=cell.tolist())
  targets.append(item);voxel.setdefault(tuple(cell),[]).append(item)
 count={str(k):len(v)for k,v in voxel.items()};stat=dict(neighbor=k,parentPairs=len(uniq),childPairs=len(pairs),minDepth=float(np.min(dist)),medianDepth=float(np.median(dist)),p90Depth=float(np.percentile(dist,90)),maxDepth=float(np.max(dist)),underPointOne=sum(x<=.1 for x in dist),underPointTwo=sum(x<=.2 for x in dist),cellTop=sorted(count.items(),key=lambda x:-x[1])[:10])
 rows.append(stat);print(stat,flush=True)
(G/(seed+'-patch-diagnosis1900.json')).write_text(json.dumps(dict(scope=__doc__,rows=rows,targets=targets,releaseReady=False),separators=(',',':')))
