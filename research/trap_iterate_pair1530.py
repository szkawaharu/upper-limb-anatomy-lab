"""Independent actual source artifact + exact native selected endpoints.
Diagnose free/owner constraints of highest remaining 90-degree contacts.
Uses source-relative static intersection diagnostics, not release acceptance."""
from pathlib import Path as P
import json,zlib,base64,hashlib,sys
import numpy as np
from scipy.spatial.transform import Rotation
from rtree.index import Index,Property
import vtk
sys.path.insert(0,str(P('scripts/experimental')))
from linear_swept_separation import certify_batch,EPS
W=P('test-results/v077-trap-iterate-pair1530');W.mkdir(parents=True,exist_ok=True)
A=next(x.parent for x in P('/tmp/stock1500').rglob('receipt.json'));R=P('research');s=.00555;H=lambda x:hashlib.sha256(x).hexdigest();J=lambda p:json.loads(p.read_text());N=lambda x:np.linalg.norm(x,axis=-1)
def getpack(name):
 m=J(R/name);raw=zlib.decompress(base64.b64decode(''.join((R/p).read_text()for p in m['parts'])));assert H(raw)==m['payloadSha256'];q=json.loads(raw);result={}
 for f in q['files']:
  b=zlib.decompress(base64.b64decode(f['data']));assert H(b)==f['sha256']and len(b)==f['bytes'];result[f['name']]=b
 return result
def oldpack(prefix,total,expected):
 rows=[J(R/f'{prefix}{i}.json')for i in range(1,total+1)];assert all(x['part']==i+1 and x['total']==total for i,x in enumerate(rows))
 raw=zlib.decompress(base64.b64decode(''.join(x['data']for x in rows)));assert H(raw)==expected;q=json.loads(raw);out={}
 for x in q['files']:
  b=zlib.decompress(base64.b64decode(x['data']));assert H(b)==x['sha'] and len(b)==x['bytes'];out[x['sha']]=b
 return out
tr=getpack('v077-20261229-0100-trap90-absolute-manifest.json');src=getpack('v077-20261229-0100-source-rest-manifest.json');dp=getpack('v077-20261229-0000-actual-manifest.json');pin=json.loads(tr['exact90-pin-proof.json'])
faces=oldpack('v077-20261228-1730-actual-native55-payload-part',35,'8a89cf1a81bad30fc303ca512e287e340b151aa7bd55713c424ba78a727692ce')
faces.update(oldpack('v077-20261228-1830-native-deltoid55-payload-part',13,'774e712503dc174ff0cf3579111849101e45a56424473e395c7b61b7573e881b'))
rect=J(A/'receipt.json');pose=next(x for x in rect['poses']if x['fullPose']['elev']==90);assert pose['bones']==pin['bones'];assert len(pose['rows'])==17 and rect['complete']
stock={}
for row in pose['rows']:
 q={}
 for k in ('rest','positions','faces','weights','lane','material'):
  f=row[k];b=(A/f['file']).read_bytes();assert H(b)==f['sha']and len(b)==f['bytes'];q[k]=b
 x=np.frombuffer(q['rest'],'<f4').reshape(-1,3).astype(float)/s;f=np.frombuffer(q['faces'],'<u4').reshape(-1,3).astype(int);y=np.frombuffer(q['positions'],'<f4').reshape(-1,3).astype(float)/s
 w=np.frombuffer(q['weights'],'<f4');c=((w==0)|(w==1));stock[row['id']]=(x,f,y,c)
names={'trap':'v59TrapUpper','mid':'v60DeltMid','post':'v60DeltPost'};regs=stock.copy();checks=[]
for rr in pin['rows']:
 k=rr['kind'];x=np.frombuffer(src[k+'-rest.f64'],'<f8').reshape(-1,3);c=np.frombuffer(src[k+'-classes.u8'],'u1');f=np.frombuffer(faces[rr['fSHA']],'<u4').reshape(-1,3).astype(int)
 raw=tr['trap90-exact.f32']if k=='trap' else dp[k+'90-exact.f32'];assert H(raw)==rr['vSHA'];y=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s
 assert H(x.tobytes())==rr['restSHA'] and H(c.tobytes())==rr['classesSHA'] and H(f.astype('<u4').tobytes())==rr['fSHA']
 for j,owner in enumerate(rr['pins'],1):
  q=x[c==j]*s;name=owner['owner']
  if name!='trunk':b=pin['bones'][name];q=Rotation.from_quat(b['q']).apply(q-np.array(b['rest']))+b['p']
  err=float(N(y[c==j]*s-q).max()/s);assert err<.00003;checks.append({'kind':k,'owner':name,'count':int((c==j).sum()),'maxMm':err})
 regs[names[k]]=(x,f,y,c>0)


T,TF,TY,TC0=regs['v59TrapUpper'];U=next(x.parent for x in P('/tmp/iterate1500').rglob('receipt.json'));re0=J(U/'receipt.json');row=re0['last'];p=U/row['name'];assert H(p.read_bytes())==row['sha256'];q=np.load(p);Y=q['positionsMm'];assert np.array_equal(q['faces'],TF) and np.array_equal(Y[TC0],TY[TC0])
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
def pair(A,F,B,G):
 if not ((A.min(0)<=B.max(0)+1e-7)&(B.min(0)<=A.max(0)+1e-7)).all():return set(),set(),0
 return enumerate_pairs(A[F],B[G])
rows=[]
for name,(X,F,Z,C) in regs.items():
 if name=='v59TrapUpper':continue
 before=pair(TY,TF,Z,F);after=pair(Y,TF,Z,F);rest=pair(T,TF,X,F)
 detail=details(before,after);new=after[0]-before[0];newRelative=after[0]-rest[0]-before[0];detail.update({'muscle':name,'sourceIntersections':len(rest[0]),'baselineSourceRelative':len(before[0]-rest[0]),'candidateSourceRelative':len(after[0]-rest[0]),'newRelativeToBoth':len(newRelative),'newPairsFixedNeighbor':sum(bool(C[F[b]].all())for a,b in new),'newPairsFixedTrap':sum(bool(TC0[TF[a]].all())for a,b in new)})
 rows.append(detail);print('TRAP_ITER_PAIR',json.dumps({k:v for k,v in detail.items()if k not in ['newIntersectionPairs','newUnresolvedPairs']}),flush=True)
 (W/'receipt.json').write_text(json.dumps({'scope':'Static nonadjacent triangle intersections, actual same body and precise trap contact candidate; source and previous pose kept distinct.','rows':rows,'releaseReady':False},indent=2))
print('TRAP_ITER_PAIR_SUMMARY',json.dumps({'bodyMuscles':len(rows),'base':sum(x['baseIntersections']for x in rows),'candidate':sum(x['candidateIntersections']for x in rows),'new':sum(x['newIntersections']for x in rows),'removed':sum(x['removedIntersections']for x in rows),'newUnresolved':sum(x['newUnresolved']for x in rows),'newRelativeToBoth':sum(x['newRelativeToBoth']for x in rows),'baselineSourceRelative':sum(x['baselineSourceRelative']for x in rows),'candidateSourceRelative':sum(x['candidateSourceRelative']for x in rows)}),flush=True)
