"""Verify exact previously archived raw mesh and evaluate protected 50k LOD
at remaining finite anchor poses. Preserve raw source vertex correspondence;
not clinical, continuous motion or release evidence."""
from pathlib import Path
from fractions import Fraction as Q
import json,hashlib,gzip,math,sys,numpy as np
H=lambda b:hashlib.sha256(b).hexdigest()
R=Path('research/20270101-0400');R0=Path('research/20270101-0300');R1=Path('research/20270101-0330')
D=Path('../grid1400');G=Path('../grid0300')
Raw=Path('../grid0200/lower-canonical0200');Lod=G/'lower-lod-all-pose-canonical0300'
Parts=[(Raw,Raw.parent/'lower-canonical-partition-h16-p000','lower-canonical-partition0200'),(Lod,G/'lower-lod-all-pose-canonical-partition-h16-p000','lower-lod-all-pose-canonical-partition0300')]
S=Q(111,20000)
def mm(v):
 a,b,c=[Q(float(x)) for x in v];return [-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S]
def check_read(d,key,m):
 k=m['files'][key];b=(d/k['file']).read_bytes();assert H(b)==k['sha256'];return np.frombuffer(b,k['dtype']).reshape(k['shape'])
sources=[]
for j,(p,a,stem) in enumerate(Parts):
 m=json.load(open(p/'manifest.json'));r=json.load(open(a/(stem+'.json')));z=np.load(a/(stem+'.npz'))
 X=check_read(p,'sourceFloat32',m);F0=check_read(p,'faces',m);F=z['faces'];pa=z['parent']
 assert H(X.tobytes())==r['sourceSHA'] and H(F.tobytes())==r['facesSHA'] and H(pa.tobytes())==r['parentsSHA']
 assert r['exactAreaConservedAllNondegenerateCutParents'] and r['closedEdgeIncidence2']
 b=(a/(stem+'-exact.json.gz')).read_bytes();assert H(b)==r['exactCoordinatesGzipSHA']
 c=gzip.decompress(b);assert H(c)==r['exactCoordinatesDecodedSHA']
 source=[mm(x) for x in X]+[[Q(x) for x in u] for u in json.loads(c)]
 assert len(source)==len(z['source'])
 src=np.array([[float(x) for x in u] for u in source],dtype='<f8')
 rawpa=check_read(p,'rawParentIds',m)[pa].astype('<u4') if j else pa
 sources.append((X,F0,F,rawpa,source,src,m))
rawX,rawF=sources[0][:2]
ids=check_read(Lod,'rawVertexIds',sources[1][-1])
assert np.array_equal(rawX[ids],sources[1][0])
angles=list(map(int,sys.argv[1:])) if len(sys.argv)>1 else [0,30,60,90,135,150,165,171]
rig={'poses':[]};rebuilt=[]
fields={0:'lower-identity-field0400',30:'lower-scapula-gap-a30-0300',60:'lower-scapula-gap-a60-0300',90:'lower-smooth-ambient-a90-h16-rank00200',135:'lower-visible-seam-a171-interguard2-0330'}
cache={}
for angle in angles:
 field=fields[min(angle,135)];a=np.load(D/(field+'.npz'))
 mt=json.load(open(D/(field+'-exact-material.json')));mo=json.load(open(D/(field+'-exact-monotone.json')))
 assert mt['allPassed'] and mo['allPassed'] and H((D/(field+'.npz')).read_bytes())==mt['fileSHA']==mo['fileSHA']
 nodes=a['field'];h=Q(float(a['step']));lo=tuple(Q(float(x)) for x in a['lo']);n=tuple(map(int,a['n']));assert h==16
 ratios=[float(v).as_integer_ratio() for v in nodes.ravel()]
 den=max(v for _,v in ratios);I=[tuple(ratios[3*i+k][0]*(den//ratios[3*i+k][1]) for k in range(3)) for i in range(len(nodes))]
 rt=fields[angle] if angle<=90 else f'lower-seam-wide-interguard2-a{angle}-0400' if angle in [150,165] else f'lower-visible-seam-a{angle}-interguard2-0330'
 lt=f'lower-lod-all-pose-a{angle}-0530';decoded=[]
 for idx,((X,F0,F,pa,source,src,m),tag) in enumerate(zip(sources,(rt,lt))):
  candidates=[r/(tag+'-part-receipt.json') for r in [R,R0,R1]]
  old=next((x for x in candidates if x.exists()),None)
  q=json.load(open(old)) if old else None
  if idx==0: assert q and q['ownerFloat32Exact'] and q['virtualOwnerFloat32Exact'] and q['edgeViolations']==q['areaViolations']==0
  else: assert q is None
  key=(field,idx)
  if key not in cache:
   Y=np.empty_like(src)
   for i,p in enumerate(source):
    u=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1) for k in range(3)]
    w0=[u[k]-cell[k] for k in range(3)];assert all(0<=v<=1 for v in w0)
    order=sorted(range(3),key=lambda k:-w0[k]);x,y,z=[w0[k] for k in order];w=[1-x,x-y,y-z,z]
    dd=math.lcm(*(v.denominator for v in w));num=[v.numerator*(dd//v.denominator) for v in w]
    assert sum(num)==dd and min(num)>=0
    j=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]];stride=[n[1]*n[2],n[2],1]
    for k in order:j.append(j[-1]+stride[k])
    Y[i]=[111*sum(num[t]*I[j[t]][k] for t in range(4))/(dd*den*20000) for k in range(3)]
   hi=Y.astype('<f4');low=(Y-hi.astype(float)).astype('<f4');dec=hi.astype(float)+low.astype(float)
   assert np.array_equal(low.astype(float),dec-hi.astype(float));cache[key]=(hi,low,dec)
  hi,low,dec=cache[key]
  arrays=[(rawX,'sourceAtlasSHA'),(rawF,'sourceFacesSHA'),(hi,'highSHA'),(low,'lowSHA'),(dec,'decodedSHA'),(src,'sourceMmSHA'),(F,'facesSHA'),(pa,'parentSHA')]
  if q:
   for arr,key in arrays:assert H(arr.tobytes())==q[key],(tag,key,H(arr.tobytes()),q[key])
  else:
   V=src[F];Z=dec[F]/float(S);E=np.linalg.norm(V-V[:,[1,2,0]],axis=-1);Qe=np.linalg.norm(Z-Z[:,[1,2,0]],axis=-1);A=np.linalg.norm(np.cross(V[:,1]-V[:,0],V[:,2]-V[:,0]),axis=1);B=np.linalg.norm(np.cross(Z[:,1]-Z[:,0],Z[:,2]-Z[:,0]),axis=1)
   assert np.all(E>0) and np.all(A>0);er=Qe/E;ar=B/A
   q=dict(mode=tag,seed=rt,scope=__doc__,childVertices=len(dec),childFaces=len(F),edgeRange=[float(er.min()),float(er.max())],areaRange=[float(ar.min()),float(ar.max())],edgeViolations=int(((er<.5)|(er>2)).sum()),areaViolations=int(((ar<.5)|(ar>2)).sum()),releaseReady=False)
   q.update({key:H(arr.tobytes()) for arr,key in arrays});assert q['edgeViolations']==q['areaViolations']==0
  O=D/(tag+'-part');O.mkdir(exist_ok=True)
  (O/'receipt.json').write_text(json.dumps(q,indent=2))
  for name,arr in [('hi',hi),('lo',low),('decoded',dec),('faces',F),('source-original',rawX),('source-faces',rawF),('parents',pa),('source-mm',src)]:arr.tofile(O/f'lower-{name}.bin')
  decoded.append(dec);rebuilt.append({'tag':tag,'decodedSHA':q['decodedSHA'],'facesSHA':q['facesSHA'],'parentSHA':q['parentSHA']});print(tag,q['decodedSHA'],flush=True)
 assert np.array_equal(decoded[0][ids],decoded[1][:len(ids)])
 q=json.load(open(D/(lt+'-part')/'receipt.json'));q['allRetainedSourceVerticesIdenticalToRaw']=True;assert len(ids)==25034;(D/(lt+'-part')/'receipt.json').write_text(json.dumps(q,indent=2))
 p=R0/f'lower-broad-neighbors-{angle}-0300.json' if angle in [30,60,90,171] else R/f'lower-seam-wide-neighbors-{angle}.json'
 if p.exists():
  x=json.load(open(p));assert x['angle']==angle;rig['poses'].append({'angle':angle,'meta':{'bones':x['rig']}})
O=Path('/tmp/stock-bone0530');O.mkdir(exist_ok=True);old=json.load(open(O/'receipt.json')) if (O/'receipt.json').exists() else {'poses':[]}; old['poses']=[q for q in old['poses'] if q['angle'] not in angles]+rig['poses'];(O/'receipt.json').write_text(json.dumps(old))
(G/('newlod-0530-reconstructed'+('-'+','.join(map(str,angles)) if len(sys.argv)>1 else '')+'.json')).write_text(json.dumps(rebuilt,indent=2))
