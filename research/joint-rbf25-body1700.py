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
W=P('test-results/v077-joint-rbf25-body1700');W.mkdir(parents=True,exist_ok=True)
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


p=P('/tmp/jointvisual1700/joint-rbf25.npz');assert H(p.read_bytes())=='151b83c9f2bc8839832487414c0de3bc87e8c31e9c9da839e8aedc3d1fef82ad';q=np.load(p)
z=np.load(R/'20261229-1600/1330-p90-levator-fields.npz');X=z['rest'];F=z['sourceFaces'];C=z['classes'];TX,TF,_,TC=regs['v59TrapUpper']
assert np.array_equal(q['levRest'][:len(X)],X) and np.array_equal(q['trapRest'][:len(TX)],TX)
def area(P,F):return N(np.cross(P[F[:,1]]-P[F[:,0]],P[F[:,2]]-P[F[:,0]]))
pairs={}
for name,x,f,rest,faces,y,parents,cls in [('levator',X,F,q['levRest'],q['levFaces'],q['levator'],q['levParents'],q['levClasses']),('trap',TX,TF,q['trapRest'],q['trapFaces'],q['trap'],q['trapParents'],q['trapClasses'])]:
 assert abs(np.bincount(parents,weights=area(rest,faces),minlength=len(f))-area(x,f)).max()<1e-8
 assert np.array_equal(y[cls==1],rest[cls==1]);b=pin['bones']['scapula' if name=='levator' else 'clavicle'];expected=(Rotation.from_quat(b['q']).apply(rest[cls==2]*s-b['rest'])+b['p'])/s;assert float(N(y[cls==2]-expected).max())<1e-9
 yr=(y*s).astype('<f4').astype(float)/s
 pairs[name]=(x,f,yr,faces,parents,cls)
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
def pair(A,F,B,G):
 if not ((A.min(0)<=B.max(0)+1e-7)&(B.min(0)<=A.max(0)+1e-7)).all():return set(),set(),0
 return enumerate_pairs(A[F],B[G])
rows=[];selfrows=[]
for kind,(x,f,yr,g,par,cls)in pairs.items():
 se=enumerate_pairs(yr[g],yr[g],g,g,True);selfrows.append({'muscle':kind,'selfPairs':len(se[0]),'unresolved':len(se[1])})
 for name,(a,b,zz,fixed)in regs.items():
  if name in ['v58Levator','v59TrapUpper']:continue
  srcp=pair(x,f,a,b);new=pair(yr,g,zz,b);ids={(int(par[i]),j)for i,j in new[0]};u={(int(par[i]),j)for i,j in new[1]}
  row={'muscle':kind,'neighbor':name,'sourceParentPairs':len(srcp[0]),'candidateChildPairs':len(new[0]),'candidateParentPairs':len(ids),'newParentRelativeSource':len(ids-srcp[0]),'newUnresolvedParent':len(u-srcp[1])};rows.append(row);print('JOINT1700_BODY_PAIR',json.dumps(row),flush=True)
  (W/'receipt.json').write_text(json.dumps({'scope':'Static source-parent actual all-body relative intersections; no release qualification.','candidateSHA':H(p.read_bytes()),'self':selfrows,'rows':rows,'releaseReady':False},indent=2))
lx,lf,ly,lg,lp,lc=pairs['levator'];tx,tf,ty,tg,tp,tc=pairs['trap'];srcp=pair(lx,lf,tx,tf);new=pair(ly,lg,ty,tg);ids={(int(lp[i]),int(tp[j]))for i,j in new[0]};u={(int(lp[i]),int(tp[j]))for i,j in new[1]};rows.append({'muscle':'levator','neighbor':'v59TrapUpper','sourceParentPairs':len(srcp[0]),'candidateChildPairs':len(new[0]),'candidateParentPairs':len(ids),'newParentRelativeSource':len(ids-srcp[0]),'newUnresolvedParent':len(u-srcp[1])})
(W/'receipt.json').write_text(json.dumps({'scope':'Static source-parent actual all-body relative intersections; no release qualification.','candidateSHA':H(p.read_bytes()),'self':selfrows,'rows':rows,'releaseReady':False},indent=2))
print('JOINT1700_BODY_SUMMARY',json.dumps({'pairs':len(rows),'self':selfrows,'newParentRelativeSource':sum(x['newParentRelativeSource']for x in rows),'newUnresolvedParent':sum(x['newUnresolvedParent']for x in rows)}),flush=True)
