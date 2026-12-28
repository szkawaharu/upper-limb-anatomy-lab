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
W=P('test-results/v077-contact-context-0130');W.mkdir(parents=True,exist_ok=True)
A=P('test-results/v077-actual-stock-2330');R=P('research');s=.00555;H=lambda x:hashlib.sha256(x).hexdigest();J=lambda p:json.loads(p.read_text());N=lambda x:np.linalg.norm(x,axis=-1)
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
def intersection(X,F,Y,G):
 a=X[F];b=Y[G];lo=b.min(1);hi=b.max(1);p=Property();p.dimension=3
 idx=Index(((i,tuple(np.r_[v,w]),None)for i,(v,w)in enumerate(zip(lo,hi))),properties=p)
 al=a.min(1);ah=a.max(1);ij=[]
 lo0=lo.min(0);hi0=hi.max(0)
 for i,(v,w)in enumerate(zip(al,ah)):
  if np.any(w<lo0-EPS) or np.any(v>hi0+EPS):continue
  ij.extend((i,j)for j in idx.intersection(tuple(np.r_[v-EPS,w+EPS])))
 full=np.array(ij,int).reshape(-1,2);found=set();unknown=set()
 for st in range(0,len(full),4096):
  k=full[st:st+4096];A=a[k[:,0]];B=b[k[:,1]];res,_=certify_batch(A,A,B,B,max_depth=0)
  for i,j in k[list(res)]:
   ij=(int(i),int(j))
   if vtk.vtkTriangle.TrianglesIntersect(*a[i].tolist(),*b[j].tolist()):found.add(ij)
   else:unknown.add(ij)
 return found,unknown,len(full)
area=lambda z,f:.5*N(np.cross(z[f[:,1]]-z[f[:,0]],z[f[:,2]]-z[f[:,0]]))
result={'scope':__doc__,'sourceArtifact':18059720821,'sourceReceiptSHA':H((A/'receipt.json').read_bytes()),'sourceMuscles':len(stock),'pins':checks,'rows':[],'releaseReady':False}
for n,m in [('v58Levator','v59TrapUpper'),('v60DeltAnt','v60DeltMid'),('v60DeltAnt','v60DeltPost'),('v60DeltMid','v60DeltPost')]:
 X,F,Q,C=regs[n];Y,G,R0,D=regs[m];rest,ru,ns=intersection(X,F,Y,G);pose,pu,np0=intersection(Q,F,R0,G);new=sorted(pose-rest);ij=np.asarray(new,int).reshape(-1,2)
 a=ij[:,0];b=ij[:,1];af=C[F[a]].all(1);bf=D[G[b]].all(1)
 va=np.unique(F[a]);vb=np.unique(G[b]);fa=np.unique(a);fb=np.unique(b)
 row={'a':n,'b':m,'sourcePairs':len(rest),'posePairs':len(pose),'newFromSource':len(new),'newUnknown':len(pu-ru),'sourceAreaA':float(area(X,F)[fa].sum()),'sourceAreaB':float(area(Y,G)[fb].sum()),'newPairsWithBothFacesAllFixed':int((af&bf).sum()),'newPairsWithAAllFixed':int(af.sum()),'newPairsWithBAllFixed':int(bf.sum()),'aUniqueIncidentVertices':len(va),'aIncidentPinned':int(C[va].sum()),'bUniqueIncidentVertices':len(vb),'bIncidentPinned':int(D[vb].sum()),'sourceAABBs':ns,'poseAABBs':np0,'newPairs':[list(x)for x in new]}
 result['rows'].append(row);print('CONTACT_CONTEXT '+json.dumps({k:v for k,v in row.items()if k!='newPairs'},separators=(',',':')),flush=True);(W/'receipt.json').write_text(json.dumps(result,indent=2))
result['complete']=len(result['rows'])==4;assert result['complete'];(W/'receipt.json').write_text(json.dumps(result,indent=2))
