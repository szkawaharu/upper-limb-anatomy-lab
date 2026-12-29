"""Exact original pectoralis source-to-existing-grid mapping and positive-volume source inventory.
No new attachment masks, no mesh replacement, no clinical claims."""
import numpy as np,json,hashlib,re,subprocess,collections,io,time
from pathlib import Path as P
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.transform import Rotation
D=P('/tmp/gap1030');D=next(f.parent for f in D.rglob('receipt.json'));O=P('test-results/v077-pec-material-source-1030');O.mkdir(parents=True,exist_ok=True)
A=P('/tmp/upper-limb-atlas');R=json.load(open(D/'receipt.json'));assert R['complete']
fr=next(x for x in R['frames']if x['pose']['tag']=='plane90');s=.00555
def H(b):return hashlib.sha256(b).hexdigest()
def read(x,dt):b=(D/x['path']).read_bytes();assert H(b)==x['sha'];return np.frombuffer(b,dt).copy()
def world(x):
 x,y,z=map(float,x) # promote IEEE32 STL values before JS-style double arithmetic
 return np.array([-(x+14)*s,1.70+(z-1341)*s,(y+72)*s+.08],float)
def rawmap(path):
 b=path.read_bytes();n=int.from_bytes(b[80:84],'little');assert len(b)==84+50*n
 dt=np.dtype([('normal','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);tri=np.frombuffer(b,dtype=dt,offset=84,count=n)['v']
 V=[];F=[];lookup={};common=[];CF=[];commonMap={};cnt=[];seen=set();raw2common=[]
 for t in tri:
  r=[];c=[]
  for raw in t:
   x=world(raw);key=tuple(np.floor(x/s+.5).astype(int))
   j=commonMap.get(key)
   if j is None:j=len(common);commonMap[key]=j;common.append(x.copy());cnt.append(1)
   else:cnt[j]+=1;common[j]+=(x-common[j])/cnt[j]
   key0=tuple(float(v)for v in raw);k=lookup.get(key0)
   if k is None:k=len(V);lookup[key0]=k;V.append(x);raw2common.append(j)
   else:assert raw2common[k]==j
   r.append(k);c.append(j)
  F.append(r);key=tuple(sorted(c))
  if len(set(c))==3 and key not in seen:seen.add(key);CF.append(c)
 return b,np.array(V)/s,np.array(F,int),np.array(raw2common,int),np.array(common,dtype='<f4'),np.array(CF,dtype='<u4')
def vol(V,F):
 x=V-V.mean(0);return float(np.einsum('ij,ij->i',x[F[:,0]],np.cross(x[F[:,1]],x[F[:,2]])).sum()/6)
def area(V,F):return np.linalg.norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]),axis=1)/2
def edge_stats(F):
 e=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,c=np.unique(e,axis=0,return_counts=True)
 return int((c==1).sum()),int((c>2).sum())
def table(p,cols):
 rows=[l.split('#')[0].split()for l in p.read_text().splitlines() if l.split('#')[0].split()]
 return np.array([[float(v)for v in q[:cols]]for q in rows[1:]],float)
def tensor(V,T):return np.stack([V[T[:,i]]-V[T[:,0]]for i in [1,2,3]],axis=2)
def tet(V,F,folder,stem,pose):
 folder.mkdir(exist_ok=True);p=folder/(stem+'.poly')
 with p.open('w')as f:
  f.write(f'{len(V)} 3 0 0\n')
  for j,v in enumerate(V,1):f.write(f'{j} {v[0]:.17g} {v[1]:.17g} {v[2]:.17g}\n')
  f.write(f'{len(F)} 0\n')
  for t in F+1:f.write(f'1 0\n3 {t[0]} {t[1]} {t[2]}\n')
  f.write('0\n0\n')
 try:r=subprocess.run(['tetgen','-pYQ',p.name],cwd=folder,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=100)
 except subprocess.TimeoutExpired:return {'success':False,'reason':'time limit'}
 if r.returncode or not (folder/(stem+'.1.node')).is_file():return {'success':False,'reason':'no conforming tetrahedron','code':r.returncode,'logTail':r.stdout[-2500:]}
 nd=table(folder/(stem+'.1.node'),4);el=table(folder/(stem+'.1.ele'),5);W=nd[:,1:];index={int(x):i for i,x in enumerate(nd[:,0])};T=np.array([[index[int(v)]for v in x[1:]]for x in el],int)
 dist,I=cKDTree(W).query(V);faces=np.sort(T[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1);uf,nf=np.unique(faces,axis=0,return_counts=True);bound=uf[nf==1];exp=np.sort(I[F],axis=1);sort=lambda x:x[np.lexsort(x.T[::-1])]
 de=np.linalg.det(tensor(W,T));wt=abs(de)/6;ratio=wt.sum()/abs(vol(V,F))
 exact=len(np.unique(I))==len(V) and dist.max()<1e-7 and np.array_equal(sort(bound),sort(exp)) and nf.max()<=2 and np.all(wt>1e-12) and abs(ratio-1)<1e-6
 result={'success':bool(exact),'tetCount':len(T),'nodes':len(W),'interior':len(W)-len(I),'boundaryExact':np.array_equal(sort(bound),sort(exp)),'maxBoundaryErrorMm':float(dist.max()),'volumeRatio':float(ratio),'minimumTetVolume':float(wt.min())}
 if not exact:return result
 # Harmonic completion is a material diagnostic, not a verified interior displacement.
 X=W.copy();X[I]=pose;interior=np.setdiff1d(np.arange(len(W)),I)
 if len(interior):
  from scipy.sparse.linalg import spsolve
  inv=np.linalg.inv(tensor(W,T));B=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=wt[:,None,None]*np.einsum('nik,njk->nij',B,B)
  rr=np.broadcast_to(T[:,:,None],K0.shape).ravel();cc=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
  X[interior]=spsolve(K[interior][:,interior].tocsc(),-K[interior][:,I]@pose)
 J=np.linalg.det(tensor(X,T))/de;bad=(J<.5)|(J>2)
 result.update({'posedNonpositive':int((J<=0).sum()),'posedBandOut':int(bad.sum()),'nonpositiveVolumeFrac':float(wt[J<=0].sum()/wt.sum()),'bandOutVolumeFrac':float(wt[bad].sum()/wt.sum()),'minJ':float(J.min()),'maxJ':float(J.max())})
 np.savez_compressed(folder/(stem+'-exact-tets.npz'),nodesMm=W,elements=T,boundaryIndices=I,restVolume=wt,restDet=de,diagnosticLiftNodes=X)
 return result
result=[]
for row in fr['pose']['targetRows']:
 id=row['id']
 if id=='v59Lat':continue
 filename=next(q['file']for q in R['source']if q['id']==id)
 b,V,F,M,C,CF=rawmap(A/filename)
 Y=read(row['positions'],'<f4').reshape(-1,3).astype(float)/s;CR=read(row['rest'],'<f4').reshape(-1,3);faces=read(row['faces'],'<u4').reshape(-1,3);w=read(row['weights'],'<f4')
 print('COMMON_MAP',id,json.dumps({'recreatedVertices':len(C),'actualVertices':len(CR),'recreatedFaces':len(CF),'actualFaces':len(faces),'restExact':bool(np.array_equal(C,CR)),'faceExact':bool(np.array_equal(CF,faces)),'maxRestError':float(np.max(abs(C-CR)))if C.shape==CR.shape else None}),flush=True)
 assert np.array_equal(C,CR) and np.array_equal(CF,faces),f'common mapping mismatch {id}'
 assert H(b)==next(q['sourceSHA']for q in R['source']if q['id']==id)
 q=fr['prep']['bones']['humerus'];Rh=Rotation.from_quat(q['q']);origin=fr['prep']['bones']['clavicle']if id=='v60PecClav'else {'q':[0,0,0,1],'rest':[0,0,0],'p':[0,0,0]};Ro=Rotation.from_quat(origin['q'])
 cr=CR.astype(float)/s;delta=V-cr[M];a=w[M].astype(float)
 lift=Y[M]+(1-a[:,None])*Ro.apply(delta)+a[:,None]*Rh.apply(delta)
 # Existing exact 0 and 1 weights preserved: verify the actual stock endpoint transforms before transfer.
 forcedOrigin=Ro.apply(cr-np.array(origin['rest'])/s)+np.array(origin['p'])/s;forcedInsertion=Rh.apply(cr-np.array(q['rest'])/s)+np.array(q['p'])/s
 pins0=(w==0);pins1=(w==1);err0=float(np.linalg.norm(Y[pins0]-forcedOrigin[pins0],axis=1).max())if pins0.any()else 0.;err1=float(np.linalg.norm(Y[pins1]-forcedInsertion[pins1],axis=1).max())if pins1.any()else 0.
 raw0=a==0;raw1=a==1
 assert err0<.001 and err1<.001,(id,err0,err1)
 # exact source transform for raw pinned vertices, not shifted target.
 lift[raw0]=Ro.apply(V[raw0]-np.array(origin['rest'])/s)+np.array(origin['p'])/s
 lift[raw1]=Rh.apply(V[raw1]-np.array(q['rest'])/s)+np.array(q['p'])/s
 E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);S=coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(len(V),len(V))).tocsr();n,L=connected_components(S,directed=False)
 rec={'id':id,'sourceSHA':H(b),'rawVertices':len(V),'rawFaces':len(F),'commonExact':True,'commonVertices':len(C),'commonFaces':len(CF),'rawFixed0':int(raw0.sum()),'rawFixed1':int(raw1.sum()),'commonFixed0':int(pins0.sum()),'commonFixed1':int(pins1.sum()),'endpointErrorsMm':[err0,err1],'components':[]}
 folder=O/id;folder.mkdir(exist_ok=True);np.savez_compressed(folder/'source-raw-and-lift.npz',positionsMm=V,faces=F,sourceToCommon=M,weights=a,rawFixed0=raw0,rawFixed1=raw1,diagnosticLiftMm=lift)
 for j in range(n):
  ix=np.flatnonzero(L==j);lookup=np.full(len(V),-1,int);lookup[ix]=np.arange(len(ix));G=lookup[F[L[F[:,0]]==j]];r=V[ix];v=lift[ix];bound,nonman=edge_stats(G);sv=vol(r,G);area0=area(r,G);area1=area(v,G);rr=area1/np.maximum(area0,1e-30)
  c={'component':j,'vertices':len(ix),'faces':len(G),'boundary':bound,'nonmanifold':nonman,'restSignedVolume':sv,'poseSignedVolumeRatio':vol(v,G)/sv if abs(sv)>1e-8 else None,'faceOut':int(((rr<.5)|(rr>2)).sum()),'fixed0':int(raw0[ix].sum()),'fixed1':int(raw1[ix].sum())}
  if bound==0 and nonman==0 and abs(sv)>1e-5 and len(ix)>=4:
   c['tetra']=tet(r,G,folder,'component'+str(j),v)
  else:c['tetra']={'success':False,'reason':'not a positive-volume closed component; preserved separately'}
  rec['components'].append(c);print('PEC_COMPONENT',id,json.dumps(c),flush=True)
 print('PEC_RAW',json.dumps(rec),flush=True);result.append(rec);(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'pose':fr['pose']['nominal'],'rows':result,'releaseReady':False},indent=2))
