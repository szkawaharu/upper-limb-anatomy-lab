"""Assemble exact C++ source cut arrays into the established partition
receipt format. Independently check all global source edge incidence,
parents and original source identity; exact per-parent rational
geometry was checked by the C++ program and independent fixture."""
from pathlib import Path
import json,numpy as np,gzip,hashlib,sys,io
from fractions import Fraction as Q
H=lambda b:hashlib.sha256(b).hexdigest();D=Path(sys.argv[1]);prefix=Path(sys.argv[2]);r=json.loads(Path(sys.argv[3]).read_text().splitlines()[-1]);m=json.load(open(D/'original/manifest.json'));g=np.load(D/'grid.npz');S=Q(111,20000)
def rd(k):
 a=m['files'][k];b=(D/'original'/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32');F=rd('faces');assert r['begin']==0 and r['end']==len(F) and r['sourceParents']==len(F) and r['closedIncidence2'] and r['exactParentAreaAndEdgeSchedule']
T=np.fromfile(str(prefix)+'-faces.bin','<u4').reshape(-1,3);P=np.fromfile(str(prefix)+'-parents.bin','<u4');K=np.fromfile(str(prefix)+'-tet.bin','<i4').reshape(-1,4);assert len(T)==len(P)==len(K)==r['children'] and np.array_equal(np.unique(P),np.arange(len(F))) and (K>=0).all() and T.max()<len(X)+r['newVertices']
E=np.sort(T[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,cnt=np.unique(E,axis=0,return_counts=True);assert np.all(cnt==2);del E,cnt
stem='component-source-partition16-1000';coords=D/(stem+'-exact.json.gz');hs=hashlib.sha256();new=np.empty((r['newVertices'],3),'<f4')
with Path(str(prefix)+'-coords.txt').open()as f,coords.open('wb')as z,gzip.GzipFile(fileobj=z,mode='wb',mtime=0,compresslevel=6)as gz:
 def write(b):hs.update(b);gz.write(b)
 write(b'[');i=0
 for line in f:
  a=line.split();assert len(a)==3;new[i]=[float(Q(x)*S)for x in a];write(((',' if i else '')+json.dumps(a,separators=(',',':'))).encode());i+=1
 assert i==len(new);write(b']')
p=D/(stem+'.npz');np.savez_compressed(p,source=np.concatenate([X,new]),faces=T,parent=P,tet=K,origin=g['origin'],step=g['step'],sourceShape=g['sourceShape'],sourceSHA=H(X.tobytes()))
ids=np.load(D/'original/global-ids.npz');I=ids['globalVertices'];J=ids['globalParents'];assert len(I)==len(X) and len(J)==len(F)
q=dict(scope=__doc__,cppReceipt=r,sourceSHA=H(X.tobytes()),sourceFacesSHA=H(F.tobytes()),sourceVertices=len(X),sourceFaces=len(F),sourceParents=len(F),globalSourceParents=len(J),globalVertexSHA=H(I.tobytes()),globalParentSHA=H(J.tobytes()),group=m['group'],sourceGroups=m['sourceGroups'],childFaces=len(T),newVertices=len(new),originalVerticesExact=True,exactAreaConservedAllNondegenerateCutParents=True,parentCoverage=len(F),parentEdgePartitionIssues=[],closedEdgeIncidence2=True,facesSHA=H(T.tobytes()),parentsSHA=H(P.tobytes()),tetSHA=H(K.tobytes()),exactCoordinatesGzipSHA=H(coords.read_bytes()),exactCoordinatesDecodedSHA=hs.hexdigest(),arraySHA=H(p.read_bytes()),releaseReady=False)
(D/(stem+'.json')).write_text(json.dumps(q,indent=2));print(q,flush=True)
# Prior Python worker run was explicitly interrupted, not concurrent.
lock=D/'partition0730.lock'
if lock.exists():lock.rmdir()
