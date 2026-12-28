"""Independent exact all-body, dense bone and both tetra reconstructions of contact-certified relaxation."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
D=P('recovery1229-0730');O=P('recovery1229-0800');A=P('recovery1229-0700/procedural');S=P('recovery1229-0430/p53');AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');s=.00555
q=np.load(D/'teresMinor-source.npz');V=q['source'];F=q['faces'];z=np.load(D/'teresMinor-bindings.npz');pin=z['origin']|z['insertion'];name='teresMinor';e=0;Y=np.fromfile(O/'solver/minor-post-contact-0.f32','<f4').reshape(-1,3).astype(float)/s
R=json.load(open(A/'receipt.json'));Q=json.load(open(S/'receipt.json'));fr=next(x for x in R['frames']if x['elev']==e);qa=next(x for x in Q['source']if x['elev']==e);assert fr['meta']['bones']==qa['meta']['bones'] and fr['meta']['fullPose']==qa['meta']['fullPose']
helper=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(helper[helper.index('class Bone:'):helper.index('rows=[]')],'bone helper','exec'))
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda X:np.r_[X,X[E].mean(1),X[F].mean(1)];p0,p1=map(sample,[V,Y]);bones={}
for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
 b=Bone(fn,fr['meta']['bones'][k]);orig=np.maximum(-b.signed(p0,False),0);old=np.maximum(-b.signed(p1),0)-orig;bones[k]=(b,orig,old)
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
oldPairs={n:pair(Y,v,g)for n,(v,g)in B.items()};oldSelf=pair(Y,Y,F,True)
def grad(X,T):return np.stack([X[T[:,i]]-X[T[:,0]]for i in [1,2,3]],axis=2)
def jdet(X,T):return np.linalg.det(grad(X,T))
tet={};offset=len(V);eo=0
for variant in ['boundary','volume20']:
 t=np.load(D/'tetra'/f'{variant}-tets.npz');W=t['nodesMm'];T=t['elements'].astype(int);I=t['tetBoundaryIndices'];idx=t['sourceBoundaryIndices'];assert np.max(abs(W[I]-V[idx]))<1e-8
 d0=jdet(W,T);vol=abs(d0)/6;inv=np.linalg.inv(grad(W,T));g=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rows=np.broadcast_to(T[:,:,None],K0.shape).ravel();cols=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rows,cols)),shape=(len(W),len(W))).tocsr();interior=np.setdiff1d(np.arange(len(W)),I);mp=np.empty(len(W),int);mp[I]=idx;mp[interior]=np.arange(offset,offset+len(interior));offset+=len(interior);solve=splu(K[interior][:,interior].tocsc());tet[variant]=(W,T,I,idx,d0,vol,K,interior,mp,solve,eo);eo+=len(T)
out=[]
for bulk in [100.,300.]:
 key=f'relax-{bulk}-certified';p=O/(key+'.f32')
 if not p.exists():continue
 r=json.load(open(O/'relax-audit.json'));meta=next(x for x in r['rows']if x['bulk']==bulk and x['tag']=='certified');assert H(p.read_bytes())==meta['surfaceSHA']
 C=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(C[pin],Y[pin]);packed=np.load(O/(key+'-nodes.npz'));volume=[]
 for variant,(W,T,I,idx,d0,vol,K,interior,mp,solve,eo)in tet.items():
  for tag in ['harmonic','exact']:
   if tag=='exact':
    X=packed['nodesMm'][mp];assert np.array_equal(X[I],C[idx]) and np.array_equal(packed['elements'][eo:eo+len(T)],mp[T])
   else:X=W.copy();X[I]=C[idx];X[interior]=solve.solve(-K[interior][:,I]@X[I])
   j=jdet(X,T)/d0;bad=(j<.95)|(j>1.05);volume.append({'variant':variant,'mode':tag,'nonpositive':int((j<=0).sum()),'bandOut':int(bad.sum()),'bandOutFrac':float(vol[bad].sum()/vol.sum()),'total':float((j*vol).sum()/vol.sum()),'min':float(j.min()),'max':float(j.max())})
 bone={};p2=sample(C)
 for k,(b,orig,old) in bones.items():
  new=np.maximum(-b.signed(p2),0)-orig;bone[k]={'oldMax':float(old.max()),'newMax':float(new.max()),'newOver.1':int((new>.1).sum()),'newViolations':int(((old<=.1)&(new>.1)).sum()),'worse':int((new>np.maximum(old,.1)+1e-6).sum())}
 self0=details(oldSelf,pair(C,C,F,True));rows=[]
 for n,(v,g)in B.items():
  x=details(oldPairs[n],pair(C,v,g));x['name']=n
  if x['baseIntersections']or x['candidateIntersections']or x['newUnresolved']:rows.append(x)
 d={'bulk':bulk,'volume':volume,'bone':bone,'self':self0,'rows':rows,'actualNew':sum(x['newIntersections']for x in rows if not x['name'].startswith('source-')),'sourceHypothesisNew':sum(x['newIntersections']for x in rows if x['name'].startswith('source-')),'exactPins':int(pin.sum())};out.append(d)
 print('INDEPENDENT',json.dumps({**{k:v for k,v in d.items()if k!='rows'},'rows':[{k:v for k,v in x.items()if not k.endswith('Pairs')}for x in rows]}),flush=True);(O/'relax-independent.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
