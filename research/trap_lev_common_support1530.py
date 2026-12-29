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
W=P('test-results/v077-trap-lev-common-support1530');W.mkdir(parents=True,exist_ok=True)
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


from scipy.spatial import cKDTree
T,TF,TY,TC=regs['v59TrapUpper'];L,LF,LY,LC=regs['v58Levator']
trapRow=next(x for x in pin['rows']if x['kind']=='trap');classes=np.frombuffer(src['trap-classes.u8'],'u1')
labels=['trunk','scapula','clavicle'];assert set(x['owner']for x in trapRow['pins'])<=set(labels)
def rigid(x,k):
 if k=='trunk':return x.copy()
 b=pin['bones'][k];return (Rotation.from_quat(b['q']).apply(x*s-np.array(b['rest']))+b['p'])/s
# Derive original levator hard-owner classes independently from exact actual
# renderer output, not alter any pins.
levRow=next(x for x in pose['rows']if x['id']=='v58Levator');w=np.frombuffer((A/levRow['weights']['file']).read_bytes(),'<f4');assert ((w==0)|(w==1)).sum()==LC.sum()
err=np.stack([N(LY-rigid(L,k))for k in labels],1)
owners=np.full(len(L),-1,int);owners[LC]=np.argmin(err[LC],1)
assert np.max(err[np.flatnonzero(LC),owners[LC]])<.0001
assert (owners[w==0]==labels.index('trunk')).all() and (owners[w==1]==labels.index('scapula')).all()
towners=np.full(len(T),-1,int)
for j,owner in enumerate(trapRow['pins'],1):towners[classes==j]=labels.index(owner['owner'])
assert np.array_equal(towners>=0,TC)
supports={k:np.unique(np.r_[T[towners==i],L[owners==i]],axis=0)for i,k in enumerate(labels)}
active=[k for k in labels if len(supports[k])];trees={k:cKDTree(supports[k])for k in active};print('HARD_GROUP_SIZES',json.dumps({k:len(v)for k,v in supports.items()}),flush=True)
rows=[]
for i,k in enumerate(active):
 for j,h in enumerate(active):
  if j<=i:continue
  d,ii=trees[h].query(supports[k]);a=int(d.argmin());b=int(ii[a]);x=supports[k][a];y=supports[h][b]
  rows.append({'groups':[k,h],'minSourceDistanceMm':float(d[a]),'countWithin.1':int((d<.1).sum()),'countWithin1':int((d<1).sum()),'closestSource':[x.tolist(),y.tolist()],'closestActualMappedSeparationMm':float(N(rigid(x[None],k)-rigid(y[None],h))[0])})
print('TRAP_LEV_SUPPORTS',json.dumps({'owners':[{'owner':k,'trapPins':int((towners==i).sum()),'levPins':int((owners==i).sum()),'uniqueSource':len(supports[k])}for i,k in enumerate(labels)],'minDistances':rows}),flush=True)
# Diagnose whether the original contact patch contains fixed points from
# conflicting groups and their measured support distance. No new pin assignments.
src0=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src0[:src0.index("D=P('recovery1229-0700')")],'pair helper','exec'))
rest=enumerate_pairs(T[TF],L[LF]);actual=enumerate_pairs(TY[TF],LY[LF]);assert len(rest[0])==1185 and len(actual[0])==1941
patch=[]
for label,pairs in [('source',rest[0]),('actual',actual[0]),('added',actual[0]-rest[0])]:
 ps=np.array(sorted(pairs),int);tv=np.unique(TF[ps[:,0]]);lv=np.unique(LF[ps[:,1]])
 Q=np.r_[T[tv],L[lv]];ds=np.stack([trees[k].query(Q)[0]for k in active],1)
 r={'region':label,'pairs':len(ps),'trapVertices':len(tv),'levatorVertices':len(lv),'ownerTrapCounts':[int((towners[tv]==i).sum())for i in range(3)],'ownerLevatorCounts':[int((owners[lv]==i).sum())for i in range(3)],'sourceSupportDistanceQuantilesMm':{k:np.quantile(ds[:,i],[0,.1,.5,.9,1]).tolist()for i,k in enumerate(active)},'sourceBoundsMm':[Q.min(0).tolist(),Q.max(0).tolist()]}
 patch.append(r);print('TRAP_LEV_SOURCE_PATCH',json.dumps(r),flush=True)
(W/'receipt.json').write_text(json.dumps({'scope':'Exact source hard-support proximity necessary test; not anatomical proof or common-field acceptance.','supportRows':rows,'patchRows':patch,'releaseReady':False},indent=2))
np.savez_compressed(W/'support-data.npz',trapRest=T,trapFaces=TF,trapPose=TY,trapOwner=towners,levatorRest=L,levatorFaces=LF,levatorPose=LY,levatorOwner=owners,**{'hard'+k:v for k,v in supports.items()})
