"""Independent source-surface and two tetra meshes, bone contacts (vertices+edges+triangle centroids), and complete actual surrounding geometry static at 0°. Not clinical or release."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
D=P('recovery1229-0730');A=P('recovery1229-0700/procedural');S=P('recovery1229-0430/p53');AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');s=.00555
q=np.load(D/'teresMinor-source.npz');V=q['source'];F=q['faces'];z=np.load(D/'teresMinor-bindings.npz');pin=z['origin']|z['insertion'];name='teresMinor';e=0
p=D/'0-minor-neo-dual.f32';raw=p.read_bytes();meta=json.load(open(D/'neo-dual-result.json'));assert hashlib.sha256(raw).hexdigest()==meta['surfaceSHA'];C=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s;Y=np.fromfile(D/'0-teresMinor-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s
assert np.array_equal(C[pin],Y[pin])
def grad(X,T):return np.stack([X[T[:,j]]-X[T[:,0]]for j in [1,2,3]],axis=2)
def jdet(X,T):return np.linalg.det(grad(X,T))
rr=[];offset=len(V);elemoff=0
for variant in['boundary','volume20']:
 t=np.load(D/'tetra'/f'{variant}-tets.npz');W=t['nodesMm'];T=t['elements'].astype(int);I=t['tetBoundaryIndices'];idx=t['sourceBoundaryIndices'];assert np.max(abs(W[I]-V[idx]))<1e-8
 d0=jdet(W,T);vol=abs(d0)/6;inv=np.linalg.inv(grad(W,T));g=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rows=np.broadcast_to(T[:,:,None],K0.shape).ravel();cols=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rows,cols)),shape=(len(W),len(W))).tocsr()
 interior=np.setdiff1d(np.arange(len(W)),I);mp=np.empty(len(W),int);mp[I]=idx;mp[interior]=np.arange(offset,offset+len(interior));offset+=len(interior);solve=splu(K[interior][:,interior].tocsc())
 for tag,P0 in [('stockDQS',Y),('neoSurface',C),('neoExactInterior',C)]:
  if tag=='neoExactInterior':
   f=D/'0-minor-neo-dual-nodes.npz';assert hashlib.sha256(f.read_bytes()).hexdigest()==meta['nodeSHA'];packed=np.load(f);X=packed['nodesMm'][mp];assert np.array_equal(X[I],C[idx]);assert np.array_equal(packed['elements'][elemoff:elemoff+len(T)],mp[T])
  else:
   X=W.copy();X[I]=P0[idx];X[interior]=solve.solve(-K[interior][:,I]@X[I])
  j=jdet(X,T)/d0;bad=(j<.95)|(j>1.05)
  rr.append({'variant':variant,'mode':tag,'nonpositive':int((j<=0).sum()),'bandOut':int(bad.sum()),'bandOutFrac':float(vol[bad].sum()/vol.sum()),'totalVolume':float((j*vol).sum()/vol.sum()),'min':float(j.min()),'max':float(j.max())})
 elemoff+=len(T)
print('volume',json.dumps(rr),flush=True)
R=json.load(open(A/'receipt.json'));Q=json.load(open(S/'receipt.json'));fr=next(x for x in R['frames']if x['elev']==e);qa=next(x for x in Q['source']if x['elev']==e);assert fr['meta']['bones']==qa['meta']['bones'] and fr['meta']['fullPose']==qa['meta']['fullPose']
helper=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(helper[helper.index('class Bone:'):helper.index('rows=[]')],'bone helper','exec'))
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda X:np.r_[X,X[E].mean(1),X[F].mean(1)]
p0,p1,p2=map(sample,[V,Y,C]);boneResult={}
for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
 b=Bone(fn,fr['meta']['bones'][k]);orig=np.maximum(-b.signed(p0,False),0);old=np.maximum(-b.signed(p1),0)-orig;new=np.maximum(-b.signed(p2),0)-orig
 boneResult[k]={'oldMaxAdditional':float(old.max()),'newMaxAdditional':float(new.max()),'oldOver.1':int((old>.1).sum()),'newOver.1':int((new>.1).sum()),'newViolations':int(((old<=.1)&(new>.1)).sum()),'worse':int((new>np.maximum(old,.1)+1e-6).sum())}
print('bone',json.dumps(boneResult),flush=True)
src=P('recovery1229-0700/procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'exact pair helper','exec'))
B={}
for a in fr['rows']:
 n=a['name']
 if n in [name,'tendonTeresMinor']:continue
 f=(A/f'{e}-{n}-faces.u32').read_bytes();v=(A/f'{e}-{n}-positions.f32').read_bytes();assert H(f)==a['facesSHA'] and H(v)==a['positionsSHA'];B[n]=(np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/s,np.frombuffer(f,'<u4').reshape(-1,3).astype(int))
for a in qa['rows']:
 n=a['id'];f=(S/a['faces']['file']).read_bytes();v=(S/a['positions']['file']).read_bytes();assert H(f)==a['faces']['sha'] and H(v)==a['positions']['sha'];B[n]=(np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/s,np.frombuffer(f,'<u4').reshape(-1,3).astype(int))
for n in ['supraspinatus','infraspinatus','teresMajor']:
 v=(D/f'{e}-{n}-harmonic-dqs.f32').read_bytes();z=np.load(D/f'{n}-source.npz');B['source-'+n]=(np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/s,z['faces'])
def pair(X,V,G,self_=False):
 if not (((X.min(0)<=V.max(0))&(V.min(0)<=X.max(0))).all()):return set(),set(),0
 return enumerate_pairs(X[F],V[G],F,G,self_)
r0=details(pair(V,V,F,True),pair(C,C,F,True));r1=details(pair(Y,Y,F,True),pair(C,C,F,True))
rows=[]
for n,(v,f) in B.items():
 d=details(pair(Y,v,f),pair(C,v,f));d['name']=n
 if d['baseIntersections'] or d['candidateIntersections'] or d['newUnresolved']:rows.append(d)
print('pairs',json.dumps({'selfVersusSource':{k:v for k,v in r0.items()if not k.endswith('Pairs')},'selfVersusDQS':{k:v for k,v in r1.items()if not k.endswith('Pairs')},'newNeighborPairs':sum(x['newIntersections']for x in rows),'newNeighborUnresolved':sum(x['newUnresolved']for x in rows)}),flush=True)
(D/'neo-dual-independent.json').write_text(json.dumps({'scope':__doc__,'volume':rr,'bone':boneResult,'selfVersusSource':r0,'selfVersusDQS':r1,'rows':rows,'releaseReady':False},indent=2))
