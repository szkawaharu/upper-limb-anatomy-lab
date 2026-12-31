"""Compare freeze-trial exact source parent sets, full bone bounds and
source-relative scapula witness clearance against same actual baseline.
Residual historical bone adverse and unresolved lower topology prevent
adoption; no claim of real-device or clinical acceptance."""
from pathlib import Path
import json,gzip,numpy as np,hashlib,importlib.util
G=Path('../grid0200');G0=Path('../grid0130');D=Path('../grid1400');R=Path('research/20270101-0000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();tag='deltoid-scapula-gap-freeze0200';base='direct-broad-normal0000'
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
guide=json.load(gzip.open(G0/'source-relative-gap-witnesses0130.json.gz'))
rows=[]
for k in ['v60DeltMid','v60DeltPost']:
 def audit(G,t):
  r=json.load(open(G/(t+'-audit0100.json')));rows=[]
  for v in r['rows']:
   z=json.load(gzip.open(G/(t+'-actual-audit')/(v['key']+'-ledger.json.gz')));rows.extend([(v['B'],x['parentA'],x['parentB'])for x in z['witnesses']])
  return set(rows),r
 a,ar=audit(G0,f'deltoid-gap-base-{k}0130');b,br=audit(G,f'deltoid-freeze-{k}0200')
 def get(t):
  P=D/(t+'-parts');q=next(x for x in json.load(open(P/'receipt.json'))['rows']if x['id']==k)
  def read(fn,typ,h):p=(P/f'{k}-{fn}.bin').read_bytes();assert H(p)==q[h];return np.frombuffer(p,typ).reshape(-1,3)
  return read('source-mm','<f8','sourceMmSHA'),read('decoded','<f8','decodedSHA')/S,read('faces','<u4','facesSHA'),q
 X,A,F,q0=get(base);XX,B,FF,q1=get(tag);assert np.array_equal(X,XX)and np.array_equal(F,FF)
 # Same visible bone surface source-gap witness target as earlier.
 targets=[v for v in guide if v['bone']=='scapula'and v['sourceNearestMuscle']==k];Q=np.array([v['bonePosedMm']for v in targets])
 with nd.Mesh(A,F)as M:da,_,_,fa,_=M.query(Q,threads=4)
 with nd.Mesh(B,F)as M:db,_,_,fb,_=M.query(Q,threads=4)
 d=da-db
 b0=json.load(gzip.open(R/f'{base}-{k}-bone.json.gz'))['rows'];bone={}
 bone1=[]
 for mode in ['shoulder','others']:
  p=Path('../grid2030')/f'tight-{tag}-{k}'/f'tight-bone-{mode}-1700.json';bone1.extend(json.load(open(p))['rows'])
 for v in bone1:
  l=v['bone'];u=next(x for x in b0 if x['bone']==l)
  if not v.get('adverseWitnesses')and not u.get('adverseWitnesses'):continue
  def summarize(a):
   q=a['levels'][-1]if a.get('levels')else {};return dict(status=a.get('status'),adverseHits=q.get('adverseSampleHits',0),maxExtra=q.get('maxExtraMm'),remaining=q.get('remaining'),adverseWitnesses=len(a.get('adverseWitnesses',[])))
  bone[l]=[summarize(u),summarize(v)]
 row=dict(muscle=k,priorParentPairs=len(a),candidateParentPairs=len(b),added=len(b-a),removed=len(a-b),newPairs=sorted(b-a),removedPairs=sorted(a-b),internal=br['internal'],unresolved=br['perAngle'][0]['unresolved'],target=dict(points=len(Q),improved=int((d>1e-6).sum()),worsened=int((d< -1e-6).sum()),insideNew=int(((da>=0)&(db<0)).sum()),uncertain=int(((fa!=0)|(fb!=0)).sum()),beforeQuantiles=np.quantile(da,[0,.25,.5,.75,1]).tolist(),afterQuantiles=np.quantile(db,[0,.25,.5,.75,1]).tolist(),reductionQuantilesMm=np.quantile(d,[0,.25,.5,.75,1]).tolist()),boneAdverseComparison=bone,releaseReady=False);rows.append(row);print({k:v for k,v in row.items()if k not in ['newPairs','removedPairs']},flush=True)
(G/'deltoid-freeze-proof0200.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
