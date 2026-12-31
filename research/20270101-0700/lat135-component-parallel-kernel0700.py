"""Parallel exact original-source triangle partition with deterministic
source-edge identity merging. Each original parent is independently
checked by existing rational polygon split/area/edge schedule. Workers
own contiguous parent ranges, merge in that order to preserve exact
shared edge topology. No face omitted or geometry changed."""
from pathlib import Path
import numpy as np,json,hashlib,sys,gzip,io,subprocess,os,time
from fractions import Fraction as Q
H=lambda b:hashlib.sha256(b).hexdigest()
P=Path(os.environ['LAT_COMPONENT_PACK']);M=json.load(open(P/'manifest.json'))
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
h=float(sys.argv[1]);phase=sys.argv[2];D=Path(os.environ['LAT_COMPONENT_TARGET']);D.mkdir(exist_ok=True,parents=True)
if len(sys.argv)>4 and sys.argv[3]=='worker':
 begin,end=int(sys.argv[4]),int(sys.argv[5]);out=D/f'chunk-{begin}-{end}';out.mkdir(exist_ok=True)
 src=Path('research/20261231-1000/partition16-1000.py').read_text().replace("P=Path('/tmp/native-lat-field0200')","P=srcpack")
 src=src.replace("D=Path('../grid1000/partition16')","D=target").replace("newcoords=[];edge_ids={}","newcoords=[];newtags=[];edge_ids={}")
 src=src.replace("edge_ids[key]=len(X)+len(newcoords);newcoords.append(q)","edge_ids[key]=len(X)+len(newcoords);newcoords.append(q);newtags.append((0,key[0],key[1]))")
 src=src.replace("parent_ids[key]=len(X)+len(newcoords);newcoords.append(q)","parent_ids[key]=len(X)+len(newcoords);newcoords.append(q);newtags.append((1,fid,-1))")
 src=src.replace("for fid,ids in enumerate(F):","for fid in range(worker_begin,worker_end):\n ids=F[fid]")
 src=src[:src.index("# All new edge coordinates were indexed")]
 src=src.replace("assert np.unique(parents).size==len(F)","assert np.array_equal(np.unique(parents),np.arange(worker_begin,worker_end))")
 src+="""
assert len(newtags)==len(newcoords) and not internal_bad
np.savez_compressed(worker_out/'chunk.npz',faces=np.asarray(FF,dtype='<u4'),parent=np.asarray(parents,dtype='<u4'),tet=np.asarray(tetkeys,dtype='<i4'),tags=np.asarray(newtags,dtype='<i4').reshape(-1,3))
with gzip.open(worker_out/'exact.json.gz','wt')as f:json.dump([[str(x)for x in q]for q in newcoords],f,separators=(',',':'))
r={'begin':worker_begin,'end':worker_end,'sourceSHA':H(X.tobytes()),'sourceFacesSHA':H(rd('faces').tobytes()),'sourceParents':len(F),'simple':int(simple[worker_begin:worker_end].sum()),'outside':int(outside[worker_begin:worker_end].sum()),'cutParents':cutfaces,'deg':deg,'maxChildren':maxchildren,'exactParentAreaAndEdgeSchedule':True,'children':len(FF),'newVertices':len(newcoords),'seconds':time.time()-start};(worker_out/'receipt.json').write_text(json.dumps(r,indent=2));print('chunk complete',worker_begin,worker_end,r['children'],flush=True)
"""
 sys.argv=[sys.argv[0],'global.npz'];exec(compile(src,'parallel-exact-parent-partition','exec'),{'target':D,'worker_begin':begin,'worker_end':end,'worker_out':out,'srcpack':P});sys.exit(0)
workers=int(sys.argv[3]);X=rd('sourceFloat32');F=rd('faces').astype(int);S=Q(111,20000);X64=X.astype(float)/float(S);ph=np.array(list(map(int,phase)))*h/2;lo=np.floor((X64.min(0)-ph)/h)*h+ph-h;hi=np.ceil((X64.max(0)-ph)/h)*h+ph+h;n=np.rint((hi-lo)/h).astype(int)+1;W=np.indices(tuple(n)).transpose(1,2,3,0)*h+lo
np.savez_compressed(D/'global.npz',origin=lo,step=h,sourceShape=n,mapped=W)
# Assign equal approximate exact-cut work by contiguous source parent range.
t=(X64-lo)/h;c=np.floor(t).astype(int);u=t-c;o=np.argsort(-u,axis=1);v=np.take_along_axis(u,o,1);away=(np.minimum(u,1-u).min(1)>1e-10)&((v[:,:2]-v[:,1:]).min(1)>1e-10);simple=away[F].all(1)&(c[F]==c[F[:,0,None]]).all((1,2))&(o[F]==o[F[:,0,None]]).all((1,2));weights=np.cumsum(np.where(simple,1,12));bounds=np.r_[0,[int(np.searchsorted(weights,weights[-1]*j/workers))for j in range(1,workers)],len(F)]
ts=time.time();procs=[]
for a,b in zip(bounds[:-1],bounds[1:]):
 f=(D/f'worker-{a}-{b}.log').open('w');p=subprocess.Popen([sys.executable,__file__,str(h),phase,'worker',str(a),str(b)],stdout=f,stderr=subprocess.STDOUT,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'});procs.append((p,f,int(a),int(b)))
for p,f,a,b in procs:
 code=p.wait();f.close();assert code==0,(a,b,code);print('worker done',a,b,flush=True)
# Deterministic merge in original source-parent order. Distinct source sheets
# have separate edge IDs; never merge unrelated vertices by proximity.
coords=[];edge={};parent={};allF=[];allP=[];allT=[];receipts=[]
for _,_,a,b in procs:
 base=D/f'chunk-{a}-{b}';r=json.load(open(base/'receipt.json'));assert r['begin']==a and r['end']==b and r['sourceSHA']==H(X.tobytes()) and r['sourceFacesSHA']==H(rd('faces').tobytes())and r['exactParentAreaAndEdgeSchedule']
 z=np.load(base/'chunk.npz');v=json.load(gzip.open(base/'exact.json.gz'));assert len(v)==len(z['tags'])==r['newVertices'];mp=np.empty(len(X)+len(v),np.uint32);mp[:len(X)]=np.arange(len(X),dtype=np.uint32)
 for i,(q,t)in enumerate(zip(v,z['tags'])):
  key=(int(t[1]),int(t[2]),tuple(q));lookup=edge if t[0]==0 else parent
  if key not in lookup:lookup[key]=len(X)+len(coords);coords.append(q)
  mp[len(X)+i]=lookup[key]
 allF.append(mp[z['faces']]);allP.append(z['parent']);allT.append(z['tet']);receipts.append(r)
faces=np.concatenate(allF);par=np.concatenate(allP);tet=np.concatenate(allT);assert np.array_equal(np.unique(par),np.arange(len(F))) and not (tet<0).any()
E=np.sort(faces[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,cnt=np.unique(E,axis=0,return_counts=True);assert np.all(cnt==2)
new=np.array([[float(Q(x)*S)for x in q]for q in coords],'<f4');stem='component-source-partition16-1000';f=D/(stem+'.npz');np.savez_compressed(f,source=np.concatenate([X,new]),faces=faces,parent=par,tet=tet,origin=lo,step=h,sourceShape=n,sourceSHA=H(X.tobytes()))
zf=D/(stem+'-exact.json.gz')
with zf.open('wb')as o,gzip.GzipFile(filename='',mode='wb',fileobj=o,compresslevel=6,mtime=0)as gz,io.TextIOWrapper(gz,encoding='utf8')as w:json.dump(coords,w,separators=(',',':'))
r={'scope':__doc__,'sourceSHA':H(X.tobytes()),'sourceFacesSHA':H(rd('faces').tobytes()),'sourceVertices':len(X),'sourceFaces':len(F),'simple':sum(x['simple']for x in receipts),'outside':sum(x['outside']for x in receipts),'cutParents':sum(x['cutParents']for x in receipts),'preexistingDegenerateParents':sum((x['deg']for x in receipts),[]),'newVertices':len(new),'childFaces':len(faces),'maxChildren':max(x['maxChildren']for x in receipts),'exactAreaConservedAllNondegenerateCutParents':True,'originalVerticesExact':True,'parentCoverage':int(np.unique(par).size),'parentEdgePartitionIssues':[],'edgeVerticesSharedBySourceIndex':len(edge),'newInteriorVertices':len(parent),'closedEdgeIncidence2':True,'facesSHA':H(faces.tobytes()),'parentsSHA':H(par.tobytes()),'tetSHA':H(tet.tobytes()),'exactCoordinatesGzipSHA':H(zf.read_bytes()),'exactCoordinatesDecodedSHA':H(gzip.decompress(zf.read_bytes())),'arraySHA':H(f.read_bytes()),'workers':workers,'seconds':time.time()-ts,'releaseReady':False}
(D/(stem+'.json')).write_text(json.dumps(r,indent=2));print(r,flush=True)
