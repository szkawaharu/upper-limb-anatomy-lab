"""Exact shared-feature audit of all four decoded common-chart
candidate surfaces, with original exact source child comparison of any
non-OK. Nonadjacent self checked separately. No acceptance claim."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np,json,gzip,hashlib,sys,time,importlib.util
D=Path('../grid1400');tag=sys.argv[1];O=D/(tag+'-parts');H=lambda b:hashlib.sha256(b).hexdigest();meta=json.load(open(O/'receipt.json'));assert meta['allShapeAndOwnersPassed'];S=Q(111,20000)
sp=importlib.util.spec_from_file_location('shared','../contact1000/exact-shared-f641600.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
rows=[]
for r in meta['rows']:
 k=r['id'];ts=time.time();A=np.fromfile(O/f'{k}-decoded.bin','<f8').reshape(-1,3);F=np.fromfile(O/f'{k}-faces.bin','<u4').reshape(-1,3);assert H(A.tobytes())==r['decodedSHA']and H(F.tobytes())==r['facesSHA'];pairs=m.pair_list(F);q=m.audit(A,F,pairs);w=[]
 if q['witnesses']:
  trap=k=='v59TrapUpper';P=D/('trap-partition-h24-p001' if trap else 'neighbor-canonical-partition-h24-p001');stem='trap-source-partition1400' if trap else 'neighbor-canonical-partition1430';z=np.load(P/(stem+'.npz'));rr=json.load(open(P/(stem+'.json')));M=rr['sourceVertices'];X=z['source'][:M] if trap else np.fromfile(D/'neighbor-canonical1430/rawAtlas.f64','<f8').reshape(-1,3);new=json.loads(gzip.decompress((P/(stem+'-exact.json.gz')).read_bytes()));assert H(X.tobytes())==rr['sourceSHA']
  rg={'vertexStart':0,'vertexEnd':M,'faceStart':0,'faceEnd':rr['sourceFaces']}if trap else next(x for x in json.load(open(D/'neighbor-canonical1430/manifest.json'))['ranges']if x['id']==k);sel=(z['parent']>=rg['faceStart'])&(z['parent']<rg['faceEnd']);idx=np.union1d(np.arange(rg['vertexStart'],rg['vertexEnd']),np.unique(z['faces'][sel]));assert np.array_equal(np.searchsorted(idx,z['faces'][sel]),F)
  @lru_cache(None)
  def src(i):
   i=int(idx[i])
   if i>=M:return tuple(Q(x)for x in new[i-M])
   a,b,c=map(lambda v:Q(float(v)),X[i]);return (a,b,c)if trap else (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
  class P0:
   def __getitem__(self,i):return src(int(i))
  p=P0()
  def normal(f):
   a,b,c=[p[int(v)]for v in f];return m.cross(m.sub(b,a),m.sub(c,a))
  for t in q['witnesses']:
   i,j=t['pair'];f=tuple(map(int,F[i]));g=tuple(map(int,F[j]));s=m.relation(p,f,g,normal(f),normal(g));w.append({**t,'sourceExactRelation':s,'newSourceSeparatedSharedFeature':s.startswith('ok')})
 rec={'id':k,'pairs':q['totalPairs'],'counts':q['counts'],'actualNonOK':len(w),'newSourceNonOK':sum(x['newSourceSeparatedSharedFeature']for x in w),'witnesses':w,'seconds':time.time()-ts};rows.append(rec);print(k,rec['pairs'],rec['actualNonOK'],rec['newSourceNonOK'],flush=True)
(O/'shared-receipt1430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
