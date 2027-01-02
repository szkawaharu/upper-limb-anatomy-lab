"""Map exact rejected-study coarse-neighbor contact parent IDs back to
original raw source faces and inherited *model* attachment masks. LAT uses
the independent archived 877-point owner list, not stock-weight endpoints.
Keep fixed/slide separate; no pin is moved and no rejected field is loaded.
A source face candidate behind a stock parent is not proof that it is the
contacting raw triangle in a future coordinated deformation."""
from pathlib import Path
import json,gzip,hashlib,numpy as np
from collections import Counter
R=Path('/tmp/stock-midpoint0030');P=Path('../grid1830');D=Path('research/20270102-1800/neighbor-ledgers');A=Path('../grid1500/deltoid-raw');N=Path('../grid1830/neighbor-raw');S=.00555
H=lambda b:hashlib.sha256(b).hexdigest();sr=json.load(open(R/'receipt.json'));C=json.load(open(D/'contact-receipt2030.json'));assert C['externalNew']==4106
native=Path('research/20261229-2330/native-lat-source2330.npz');assert H(native.read_bytes())=='e497ca916dd6dc635b65f0050b39409d13deca011c44956e4269fe9ff1196828';z=np.load(native);X=z['X'];F=z['F'];lab=z['labels'];sf=z['sourceFaceIDs'];assert np.array_equal(np.sort(sf),np.arange(227978)) and (lab[F]==lab[F][:,:1]).all()
supp=json.load(open('research/20261229-2330/native-source-supports2330.json'));pins=np.full(len(X),-1,int)
for k in [0,7,8,9]:
 idx=np.flatnonzero(lab==k);v=supp['sheet'][str(k)];pins[idx[np.asarray(v['fixed'],int)]]=v['owners']
assert (pins>=0).sum()==877 and (pins==1).sum()==38
raw=Path('/tmp/atlas0530/FMA13358.stl').read_bytes();r=json.load(open('research/20261231-0330/atlas-receipt0330.json'));assert H(raw)==next(i['sha256']for i in r['verified']if i['id']=='FMA13358')
dt=np.dtype([('normal','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);orig=np.frombuffer(raw,dtype=dt,offset=84)['v'][sf].astype(float);orig=np.stack([-(orig[:,:,0]+14),1.7/S+orig[:,:,2]-1341,orig[:,:,1]+72+.08/S],axis=2);actual=X[F]
def sorted_corners(q):
 j=np.lexsort((q[:,:,2],q[:,:,1],q[:,:,0]),axis=1);return np.take_along_axis(q,j[:,:,None],axis=1)
# Original archive and raw STL preserve each face identity; float32 world
# encoding is checked separately. Small source reconstruction arithmetic
# differences are explicitly reported, not used as positional ownership.
orig=sorted_corners(orig);actual=sorted_corners(actual);err=np.linalg.norm(orig-actual,axis=2);encA=(orig*S).astype('<f4');encB=(actual*S).astype('<f4')
print('LAT raw face corner delta',float(err.max()),int((err>1e-4).sum()),'float32 mismatches',int(np.any(encA!=encB,axis=2).sum()),flush=True);assert err.max()<.0002
latParent=np.fromfile(N/'v59Lat-coarseFaceParents.bin','<i4')[sf];latG=lab[F][:,0];latMasks={'fixed':pins>=0,'slide':(pins>=0)&(pins!=1)}
def stock(k,field,typ):
 q=next(x for x in sr['source']if x['id']==k)['files'][field];b=(R/'reference'/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,typ)
def checked_receipt(p,k):
 r=json.load(open(p/'receipt.json'));q=next(x for x in r['rows']if x['id']==k);assert q['materialOK'] and q['sourceExact'];return q
def neighbor(k):
 if k=='v59Lat':return F,latParent,latMasks,latG,'archived native LAT exact source face IDs with independent fixed and slide pin masks'
 if k=='v58Serratus':
  root=P/'serratus';r=json.load(open(root/'receipt.json'));assert r['sourceExact']and r['sourceTopologyOK'];f=np.fromfile(root/'faces.bin','<u4').reshape(-1,3);m=np.fromfile(root/'materialFaceToStock.bin','<i4');a=np.fromfile(root/'proxyStatic.bin','u1').astype(bool);assert a.sum()==56829
  return f,m,{'existingStaticProxy':a},np.zeros(len(f),int),'exact serratus raw surface; existing stock static proxy only (no new scapular assignment)'
 root=A if k=='v60DeltAnt' else N;row=checked_receipt(root,k);f=np.fromfile(root/f'{k}-faces.bin','<u4').reshape(-1,3);m=np.fromfile(root/f'{k}-faceP.bin','<i4');rawParent=np.fromfile(root/f'{k}-parent.bin','<u4');w=stock(k,'weights','<f4')[rawParent];a=(w==0)|(w==1)
 return f,m,{'existingStockEndpointProxy':a},np.zeros(len(f),int),'exact raw source; inherited stock endpoint weights only, not anatomical footprint evidence'
rows=[]
for c in C['rows']:
 k,l=c['A'],c['B']
 if not c['newSourceSeparatedParentPairs']:continue
 q=json.load(gzip.open(D/f'{k}--{l}-ledger.json.gz'));assert q['newSourceSeparatedParentPairs']==c['newSourceSeparatedParentPairs'];par=np.array([i['parentB']for i in q['witnesses']],int);u,counts=np.unique(par,return_counts=True);f,m,masks,g,scope=neighbor(l);assert len(f)==len(m)==len(g)
 # Stable indexing by coarse parent. A stock parent may contain multiple
 # original atlas triangles; retain all, avoid treating one as unique.
 order=np.argsort(m,kind='stable');values=m[order];groups=[order[np.searchsorted(values,t,'left'):np.searchsorted(values,t,'right')]for t in u];missing=[int(t)for t,v in zip(u,groups)if not len(v)];assert not missing
 memberships={str(int(g0)):int(sum(n for vv,n in zip(groups,counts)if (g[vv]==g0).any()))for g0 in np.unique(g)}
 allFace=np.unique(np.concatenate(groups));out=dict(muscle=k,neighbor=l,exactLedgerPairs=len(par),uniqueCoarseNeighborParents=len(u),rawCandidates=len(allFace),unmappedParents=missing,groupsWeightedPairs=memberships,sourceScope=scope,profiles={})
 for mode,m0 in masks.items():
  n0=m0[f[allFace]].sum(1);nfree=[];allfree=[];anyp=[];allp=[]
  for vv in groups:
   nn=m0[f[vv]].sum(1);nfree.append(bool((nn==0).any()));allfree.append(bool((nn==0).all()));anyp.append(bool((nn>0).any()));allp.append(bool((nn==3).all()))
  out['profiles'][mode]=dict(rawSourceFacesAllFree=int((n0==0).sum()),rawFacesPartlyPinned=int(((n0>0)&(n0<3)).sum()),rawFacesAllPinned=int((n0==3).sum()),pairsAnyFreeFace=int(counts[np.array(nfree)].sum()),pairsAllPossibleFacesFree=int(counts[np.array(allfree)].sum()),pairsAnyPinInPossibleFaces=int(counts[np.array(anyp)].sum()),pairsAllPossibleFacesAllPinned=int(counts[np.array(allp)].sum()))
 rows.append(out);print(k,l,out['exactLedgerPairs'],out['rawCandidates'],memberships,out['profiles'],flush=True)
report=dict(scope=__doc__,latSourceArchiveSHA=H(native.read_bytes()),latRawFaceCornerMaxMm=float(err.max()),latRawCornerMismatchesAboveP0001=int((err>.0001).sum()),latFloat32CornerMismatches=int(np.any(encA!=encB,axis=2).sum()),rows=rows,releaseReady=False)
(P/'raw-contact-owner-map1830.json').write_text(json.dumps(report,indent=2)+'\n')
