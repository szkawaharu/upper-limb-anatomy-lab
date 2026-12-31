"""Rebuild all nine measured actual-display neighbor tables from the
verified A/B/C WebKit payloads and exact measured source-rig receipts.
Only the upper/middle local corrected fields change in candidate B.
Source parent identities stay identical; no new rendering claim."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
D=Path('../grid1400');G=Path('../grid0100');O=Path('../grid0130');R=Path('/tmp/stock-grid0030');N=O/'nine-neighbors';N.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(R/'receipt.json'));prev=json.load(gzip.open('research/20270101-0030/stock-grid-receipt0030.json.gz'));assert sr['source']==prev['source'] and sr['poses']==prev['poses'] and sr['allPassed']
angles=[x['angle']for x in sr['poses']];assert angles==[134.5+i/16 for i in range(9)]
old=json.load(open(G/'actual-neighbors0100.json'))['neighbors'];um=json.load(open(G/'upper-neighbors0100.json'))['neighbors'];middleOrig=next(x for x in um if x['muscle']=='v59TrapMiddle');upperOrig=next(x for x in old if x['muscle']=='v59TrapUpper');old=old+[middleOrig]
def readFile(path,typ,sha):
 b=path.read_bytes();assert H(b)==sha,(path,sha);return np.frombuffer(b,typ).reshape(-1,3)
def payload(p,k,a):
 mode='pose-'+format(a,'.10g').replace('.','p');m=json.load(open(p/'manifest.json'));q=next(x for x in m['rows']if x['mode']==mode and x['kind']==k)
 hi=readFile(p/q['hi'],'<f4',q['highSHA']);lo=readFile(p/q['lo'],'<f4',q['lowSHA']);F=readFile(p/q['f'],'<u4',q['facesSHA']);V=hi.astype(float)+lo;assert H(V.tobytes())==q['decodedSHA'];return V,F,q
def candidate(tag,prefix,orig):
 p=D/(tag+'-part');q=json.load(open(p/'receipt.json'));f={}
 for k,n,t,h in [('source',prefix+'-source-original.bin','<f8','sourceSHA' if prefix=='trap' else 'sourceAtlasSHA'),('source-faces',prefix+'-source-faces.bin','<u4','sourceFacesSHA'),('positions',prefix+'-decoded.bin','<f8','decodedSHA'),('faces',prefix+'-faces.bin','<u4','facesSHA'),('parents',prefix+'-parents.bin','<u4','parentSHA')]:
  a=p/n;assert H(a.read_bytes())==q[h];f[k]=dict(path=str(a),hash=q[h],dtype=t)
 assert f['source']['hash']==orig['files']['source']['hash'] and f['source-faces']['hash']==orig['files']['source-faces']['hash'],(tag,'source')
 return dict(id=orig['muscle']+'_'+f['positions']['hash'][:12],muscle=orig['muscle'],files=f,angles=angles,sourceUnits=orig['sourceUnits'])
upperB=candidate('upper-contact-h3-bidirectional-b0130','trap',upperOrig);middleB=candidate('middle-trap-localh2-depth-edges0100','middle',middleOrig)
rows={}
for p in sr['poses']:
 a=p['angle'];group='ABC'[angles.index(a)//3];pp=G/(group+'-payload')
 for src in sr['source']:
  k=src['id']
  if k in ['v59TrapUpper','v59TrapMiddle']:continue
  ref=next(x for x in old if x['muscle']==k);f=dict(ref['files'])
  if k in ['v60DeltMid','v60DeltPost']:
   V,F,q=payload(pp,k,a);assert H(F.tobytes())==f['faces']['hash'],(k,a)
   sh=q['decodedSHA'];path=N/(k+'-'+sh[:12]+'.f64');V.tofile(path);f['positions']=dict(path=str(path),hash=sh,dtype='<f8')
  else:
   z=p['files'][k];path=R/z['name'];assert H(path.read_bytes())==z['sha'];sh=z['sha'];f['positions']=dict(path=str(path),hash=sh,dtype='<f4')
  key=k+'_'+sh[:12]
  if key not in rows:rows[key]=dict(id=key,muscle=k,sourceUnits=ref['sourceUnits'],files=f,angles=[])
  assert rows[key]['files']['positions']['hash']==sh;rows[key]['angles'].append(a)
u0=dict(upperOrig,angles=angles);m0=dict(middleOrig,angles=angles)
for variant,up,mid in [('base',u0,m0),('B',upperB,middleB)]:
 for mover,other in [('upper',mid),('middle',up)]:
  ns=list(rows.values())+[other];assert all(sum(a in x['angles']for x in ns)==16 for a in angles)
  (O/f'nine-{variant}-{mover}-neighbors0130.json').write_text(json.dumps(dict(scope=__doc__,variant=variant,mover=mover,angles=angles,neighbors=ns,releaseReady=False),indent=2))
print('All 9 measured stock source/pose byte identities, exact prior split payloads, unique actual external meshes',len(rows)+1)
