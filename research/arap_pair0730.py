"""Compare same source topology DQS and ARAP teres minor: exact contact pair identities. Includes 17 atlas and 90 remaining procedural parts at 101°."""
from pathlib import Path as P
import json,numpy as np,hashlib
D=P('recovery1229-0730');A=P('recovery1229-0700/procedural');S=P('recovery1229-0430/p53')
src=P('recovery1229-0700/procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'exact pair helper','exec'))
s=.00555;name='teresMinor';e=101
q=np.load(D/f'{name}-source.npz');F=q['faces'];X=np.fromfile(D/f'{e}-{name}-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s
R=json.load(open(A/'receipt.json'));Q=json.load(open(S/'receipt.json'));fr=next(x for x in R['frames']if x['elev']==e);qa=next(x for x in Q['source']if x['elev']==e);assert fr['meta']['bones']==qa['meta']['bones'] and fr['meta']['fullPose']==qa['meta']['fullPose']
B={}
for a in fr['rows']:
 n=a['name']
 if n in [name,'tendonTeresMinor']:continue
 f=(A/f'{e}-{n}-faces.u32').read_bytes();v=(A/f'{e}-{n}-positions.f32').read_bytes();assert H(f)==a['facesSHA'] and H(v)==a['positionsSHA'];B[n]=(np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/s,np.frombuffer(f,'<u4').reshape(-1,3).astype(int))
for a in qa['rows']:
 n=a['id'];f=(S/a['faces']['file']).read_bytes();v=(S/a['positions']['file']).read_bytes();assert H(f)==a['faces']['sha'] and H(v)==a['positions']['sha'];B[n]=(np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/s,np.frombuffer(f,'<u4').reshape(-1,3).astype(int))
# additionally source topology peers when all four replaced (separate).
for n in ['supraspinatus','infraspinatus','teresMajor']:
 v=(D/f'{e}-{n}-harmonic-dqs.f32').read_bytes();z=np.load(D/f'{n}-source.npz');B['source-'+n]=(np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/s,z['faces'])
def pairs(V,W,G,self_=False):
 if not (((V.min(0)<=W.max(0))&(W.min(0)<=V.max(0))).all()):return set(),set(),0
 return enumerate_pairs(V[F],W[G],F,G,self_)
b0={n:pairs(X,v,f)for n,(v,f)in B.items()};se0=pairs(X,X,F,True)
rows=[]
for lam in [.05,.25]:
 Y=np.fromfile(D/f'{e}-{name}-arap-{lam}.f32','<f4').reshape(-1,3).astype(float)/s
 p=np.load(D/f'{name}-bindings.npz');pin=p['origin']|p['insertion'];assert np.array_equal(X[pin],Y[pin])
 r={'lambda':lam,'sameExactPins':int(pin.sum()),'sha256':H((D/f'{e}-{name}-arap-{lam}.f32').read_bytes()),'self':details(se0,pairs(Y,Y,F,True)),'rows':[]}
 for n,(v,f)in B.items():
  a=details(b0[n],pairs(Y,v,f));a['name']=n
  if a['baseIntersections'] or a['candidateIntersections'] or a['newUnresolved']:r['rows'].append(a)
 rows.append(r)
 print(json.dumps({'lambda':lam,'self':{k:v for k,v in r['self'].items()if not k.endswith('Pairs')},'base':sum(x['baseIntersections']for x in r['rows']),'candidate':sum(x['candidateIntersections']for x in r['rows']),'new':sum(x['newIntersections']for x in r['rows']),'newUnresolved':sum(x['newUnresolved']for x in r['rows']),'top':[(x['name'],x['newIntersections'],x['newUnresolved'])for x in r['rows']if x['newIntersections']or x['newUnresolved']]}),flush=True)
 (D/'arap-pair-audit.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
