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
W=P('test-results/v077-lev-radial-refined-body1600');W.mkdir(parents=True,exist_ok=True)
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


# Exact archived source and dyadic candidate. Source original parent faces
# compared, not raw counts of differently subdivided triangles.
src0=R/'20261229-1600/1330-p90-levator-fields.npz';assert H(src0.read_bytes())=='dee2cd1397be0171f04046523baeca841cf828284e22000692f59e5603ce644e';z=np.load(src0);X=z['rest'];F=z['sourceFaces'];C=z['classes']
candidate=R/'20261229-1600/levator90-radial-refined.npz';assert H(candidate.read_bytes())=='ea968a05ce3c3e3c7e3f8e34d4644e7a997ed9796cdf3b676657a9bc044684c2';q=np.load(candidate);V=q['sourceMm'];G=q['faces'];Y=q['positionsMm'];PARENT=q['parentFaces'];CL=q['classes'];assert np.array_equal(V[:len(X)],X) and np.array_equal(CL[:len(C)],C)
bone=pin['bones']['scapula'];expect=(Rotation.from_quat(bone['q']).apply(V*s-bone['rest'])+bone['p'])/s;assert np.array_equal(Y[CL==1],V[CL==1]);assert float(N(Y[CL==2]-expect[CL==2]).max())<1e-10
def area(P,F):return N(np.cross(P[F[:,1]]-P[F[:,0]],P[F[:,2]]-P[F[:,0]]))
srcArea=area(X,F);subArea=area(V,G);assert abs(np.bincount(PARENT,weights=subArea,minlength=len(F))-srcArea).max()<1e-8
a=area(Y,G)/subArea;E=np.unique(np.sort(G[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);e=N(V[E[:,1]]-V[E[:,0]]);ev=e>=.5;er=N(Y[E[ev,1]]-Y[E[ev,0]])/e[ev];assert a.min()>=.5 and a.max()<=2 and er.min()>=.5 and er.max()<=2
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
# Rendered Float32 rounded positions; fixed world values also rounded in viewer.
Yr=(Y*s).astype('<f4').astype(float)/s
selfq=enumerate_pairs(Yr[G],Yr[G],G,G,True);print('LEV1600_FLOAT32_SELF',json.dumps({'candidate':len(selfq[0]),'unresolved':len(selfq[1])}),flush=True)
def pair(A,F,B,G):
 if not ((A.min(0)<=B.max(0)+1e-7)&(B.min(0)<=A.max(0)+1e-7)).all():return set(),set(),0
 return enumerate_pairs(A[F],B[G])
rows=[]
for name,(A,B,Z,fixed) in regs.items():
 if name=='v58Levator':continue
 base=pair(X,F,A,B);new=pair(Yr,G,Z,B);ids={(int(PARENT[i]),j)for i,j in new[0]};u={(int(PARENT[i]),j)for i,j in new[1]};extra=ids-base[0]
 row={'muscle':name,'sourceParentPairs':len(base[0]),'candidateChildPairs':len(new[0]),'candidateParentPairs':len(ids),'newParentRelativeSource':len(extra),'newUnresolvedParent':len(u-base[1]),'sourceUnresolved':len(base[1]),'fixedAllNeighborPairs':sum(bool(fixed[B[j]].all())for i,j in extra),'fixedAllLevatorParentPairs':sum(bool((C[F[i]]!=0).all())for i,j in extra)}
 rows.append(row);print('LEV1600_BODY_PAIR',json.dumps(row),flush=True)
 (W/'receipt.json').write_text(json.dumps({'scope':'Static parent-labelled actual same-body comparison of exact-source levator subdivision; no clinical or continuous release qualification.','candidateSHA':H(candidate.read_bytes()),'self':{'pairs':len(selfq[0]),'unresolved':len(selfq[1])},'rows':rows,'releaseReady':False},indent=2))
print('LEV1600_BODY_SUMMARY',json.dumps({'muscles':len(rows),'candidateParentPairs':sum(x['candidateParentPairs']for x in rows),'newParentRelativeSource':sum(x['newParentRelativeSource']for x in rows),'newUnresolvedParent':sum(x['newUnresolvedParent']for x in rows)}),flush=True)
