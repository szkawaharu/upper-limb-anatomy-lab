"""Independent exact source-row proof that shared extended H4 candidate
has identical global values on every nonzero support of every exact
middle conforming vertex outside H2 cube, H2 boundary and inherited
virtual owner points. Thus all middle decoded bytes stay identical
without reassigning or moving pins. No clinical claim."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,hashlib,sys
D=Path('../grid1400');G=Path('../grid1500');O=Path('../grid1700');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
tag=sys.argv[1];oldtag='middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600-patchguard1630-crease1630-dense-scap1630-adaptive1630';old=np.load(D/(oldtag+'.npz'));new=np.load(D/(tag+'.npz'));on=np.indices(tuple(old['n'])).reshape(3,-1).T*4+old['lo'];ix=np.ravel_multi_index(np.rint((on-new['lo'])/4).astype(int).T,tuple(new['n']));assert np.array_equal(on,new['lo']+np.array(np.unravel_index(ix,tuple(new['n']))).T*4);changed=(new['field'][ix]!=old['field']).any(1)
l=np.load(G/'middle-last-local-h2-1600.npz');inside=((on>=l['lo'])&(on<=l['lo']+(l['n']-1)*2)).all(1);assert not changed[inside].any() and not changed[old['pinScapula']].any()
p=G/'middle-last-local-h2-1600-source1630';r=json.load(open(p/'receipt.json'));raw=np.fromfile(D/'middle-canonical1430/rawAtlas.f64','<f8').reshape(-1,3);F0=np.fromfile(D/'middle-canonical1430/faces.u32','<u4');assert H(raw.tobytes())==r['sourceSHA']and H(F0.tobytes())==r['originalFacesSHA'];b=(p/'new-exact.json.gz').read_bytes();assert H(b)==r['coordsGzipSHA']
def canonical(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
pts=[canonical(x)for x in raw]+[tuple(Q(x)for x in q)for q in json.loads(gzip.decompress(b))]
sr=json.load(open('/tmp/stock-component1000/receipt.json'));st=next(x for x in sr['source']if x['id']=='v59TrapMiddle');R=Path('/tmp/stock-component1000/reference');w=np.fromfile(R/st['files']['weights']['name'],'<f4');C=np.fromfile(R/st['files']['rest']['name'],'<f4').reshape(-1,3);vpts=[tuple(Q(float(x))/S for x in v)for v in C[w==1]];lo=tuple(Q(float(x))for x in old['lo']);n=tuple(map(int,old['n']));stride=[n[1]*n[2],n[2],1];pLo=tuple(Q(float(x))for x in l['lo']);pHi=tuple(pLo[k]+(int(l['n'][k])-1)*2 for k in range(3))
def support(p):
 u=[(p[k]-lo[k])/4 for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in q);order=sorted(range(3),key=lambda k:-q[k]);a,b,c=[q[k]for k in order];w=[1-a,a-b,b-c,c];ids=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]]
 for k in order:ids.append(ids[-1]+stride[k])
 return [i for i,v in zip(ids,w)if v]
def test(xs):
 inside=0;sup=set();bad=[]
 for i,p in enumerate(xs):
  if all(pLo[k]<=p[k]<=pHi[k]for k in range(3)):inside+=1;continue
  S0=support(p);sup.update(S0)
  if changed[S0].any():bad.append(dict(index=i,changedNodes=[int(v)for v in S0 if changed[v]]))
 return dict(points=len(xs),insideUnchangedH2=inside,nonzeroH4Support=len(sup),failed=len(bad),witnesses=bad[:20])
a=test(pts);v=test(vpts);assert a['failed']==v['failed']==0,(a,v)
rec=dict(scope=__doc__,tag=tag,oldFieldSHA=H(old['field'].tobytes()),newFieldSHA=H(new['field'].tobytes()),oldGridNodes=len(on),changedOldUnusedNodes=int(changed.sum()),frozenH2CoarseNodes=int(inside.sum()),rawStrongOwnerNodes=len(old['pinScapula']),sourceSurface=a,virtualOwner=v,exactValueEquality=True,middleDecodedSHA=json.load(open(D/'middle-last-local-h2-1600-combined-adaptive1630-part/receipt.json'))['decodedSHA'],releaseReady=False);(O/(tag+'-middle-preserved1700.json')).write_text(json.dumps(rec,indent=2));print(rec,flush=True)
