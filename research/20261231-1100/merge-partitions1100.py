"""Merge two independent exact source partitions by original group and
global parent IDs: group7 uses revised chart, all other groups keep
unchanged 16mm partition. New vertices compacted without combining distinct
source sheets. Full source conformity verified on every child by evaluator."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,io,sys
H=lambda b:hashlib.sha256(b).hexdigest()
h,phase=sys.argv[1:];D=Path('../grid1100');B=Path('../grid1000/partition16');C=D/f'partition-g7-h{h}-p{phase}';O=D/f'mixed-h{h}-p{phase}';O.mkdir(exist_ok=True)
def load(b,n):
 m=json.load(open(b/(n+'.json')));p=np.load(b/(n+'.npz'));raw=gzip.decompress((b/(n+'-exact.json.gz')).read_bytes())
 assert H(raw)==m['exactCoordinatesDecodedSHA'] and H(p['faces'].tobytes())==m['facesSHA']and H(p['parent'].tobytes())==m['parentsSHA']and H(p['tet'].tobytes())==m['tetSHA']
 return m,p,json.loads(raw)
bm,b,bq=load(B,'component-source-partition16-1000');cm,c,cq=load(C,'group7-partition1100')
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'))
def rd(k):
 r=M['files'][k];data=(P/r['file']).read_bytes();assert H(data)==r['sha256'];return np.frombuffer(data,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');F0=rd('faces').astype(int);n0=len(X0);a=np.load('research/20261229-2330/native-lat-source2330.npz');assert np.array_equal(a['F'],F0);grp=np.where(a['labels']==9,0,a['labels'])
assert np.array_equal(b['source'][:n0],X0)and np.array_equal(c['source'][:n0],X0)
assert np.all(grp[F0[c['parent'],0]]==7)
sel=grp[F0[b['parent'],0]]!=7;bfaces=b['faces'][sel];used=np.unique(bfaces[bfaces>=n0]);mapping=np.empty(len(b['source']),int);mapping[:n0]=np.arange(n0);mapping[used]=np.arange(n0,n0+len(used))
F1=mapping[bfaces].astype('<u4');F2=c['faces'].copy();F2[F2>=n0]+=len(used);F=np.concatenate([F1,F2]);parents=np.r_[b['parent'][sel],c['parent']].astype('<u4');tet=np.concatenate([b['tet'][sel],c['tet']])
assert np.unique(parents).size==len(F0);src=np.concatenate([X0,b['source'][used],c['source'][n0:]]);new=[bq[i-n0]for i in used]+cq
assert len(src)==n0+len(new);fg=grp[F0[parents,0]];vg=np.full(len(src),-1,int);vg[:n0]=grp
for k in range(3):np.maximum.at(vg,F[:,k],fg)
assert np.all(vg[F]==fg[:,None]) and (vg>=0).all();E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,cnt=np.unique(E,axis=0,return_counts=True);assert np.all(cnt==2)
zpath=O/'mixed-exact.json.gz'
with zpath.open('wb')as f,gzip.GzipFile(filename='',mode='wb',fileobj=f,compresslevel=6,mtime=0)as z,io.TextIOWrapper(z,encoding='utf8')as w:json.dump(new,w,separators=(',',':'))
np.savez_compressed(O/'mixed.npz',source=src,faces=F,parent=parents,tet=tet,baseOrigin=b['origin'],baseStep=b['step'],group7Origin=c['origin'],group7Step=c['step'])
meta={'scope':__doc__,'sourceSHA':H(X0.tobytes()),'sourceParents':len(F0),'children':len(F),'vertices':len(src),'group7Children':len(F2),'baseChildren':len(F1),'parentCoverage':len(np.unique(parents)),'closedEdgeIncidence2':True,'basePartitionSHA':bm['arraySHA'],'group7PartitionSHA':cm['arraySHA'],'facesSHA':H(F.tobytes()),'parentsSHA':H(parents.tobytes()),'tetSHA':H(tet.tobytes()),'exactCoordinatesDecodedSHA':H(gzip.decompress(zpath.read_bytes())),'exactCoordinatesGzipSHA':H(zpath.read_bytes()),'releaseReady':False}
(O/'mixed.json').write_text(json.dumps(meta,indent=2));print(meta,flush=True)
