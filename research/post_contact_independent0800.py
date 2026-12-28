"""Independent exact body source contact candidate checks: dense bone sampling, self and surrounding triangles,
two independent material interiors. No release or physical device certification."""
import numpy as np,json,gzip,hashlib,zipfile,io,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from pathlib import Path as P
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
R=P('research');OUT=P('test-results/v077-post-contact-independent-0800');OUT.mkdir(parents=True,exist_ok=True)
src=(R/'stock_contact_fixed0800.py').read_text();exec(compile(src[:src.index('def pair(X,V,G):')],'verified stock data and peers','exec'))
prev=C.copy();PP=P('/tmp/post0800');PP=next(x.parent for x in PP.rglob('receipt.json'));rc=json.load(open(PP/'receipt.json'))
raw=(PP/'minor-post-contact-0.f32').read_bytes();assert H(raw)==rc['surfaceSHA']=='231bda9b19873924e9fe8421c0b12d5d5f52d9b951678265a0bb3ade31b1aca3';C=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s
b=gzip.decompress((R/'cuff-0730/minor-source-rest.f64.gz').read_bytes());m=json.load(open(R/'cuff-0730/minor-rest-manifest.json'));assert H(b)==m['rawSHA'];V=np.frombuffer(b,'<f8').reshape(-1,3).copy();assert np.array_equal(C[pin],Y[pin])and len(V)==len(C)
# exact material topology and recompute independent harmonic reconstruction.
parts=[(R/k['name']).read_bytes()for k in meta['parts']];assert all(H(b)==k['sha256']for b,k in zip(parts,meta['parts']));archive=b''.join(parts);assert H(archive)==meta['sha256'];Z=zipfile.ZipFile(io.BytesIO(archive))
def grad(X,E):return np.stack([X[E[:,i]]-X[E[:,0]]for i in [1,2,3]],axis=2)
def jdet(X,E):return np.linalg.det(grad(X,E))
rr=[];offset=len(V);elemoff=0
nodeFile=PP/'minor-post-contact-0-nodes.npz';assert H(nodeFile.read_bytes())==rc['nodesSHA']=='3d7e1bdfa056270103e732fbd7f75b26b466276113ccf99c8e6dd58ee1fc256f';packed=np.load(nodeFile)
for variant in ['boundary','volume20']:
 t=np.load(io.BytesIO(Z.read('tetra/'+variant+'-tets.npz')));W=t['nodesMm'];T=t['elements'].astype(int);I=t['tetBoundaryIndices'];idx=t['sourceBoundaryIndices'];assert np.max(abs(W[I]-V[idx]))<1e-8
 d0=jdet(W,T);vol=abs(d0)/6;inv=np.linalg.inv(grad(W,T));g=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rows=np.broadcast_to(T[:,:,None],K0.shape).ravel();cols=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rows,cols)),shape=(len(W),len(W))).tocsr()
 interior=np.setdiff1d(np.arange(len(W)),I);mp=np.empty(len(W),int);mp[I]=idx;mp[interior]=np.arange(offset,offset+len(interior));offset+=len(interior);solve=splu(K[interior][:,interior].tocsc())
 for tag,Pa in [('prevDualSurface',prev),('contactSurface',C),('contactExactInterior',C)]:
  if tag=='contactExactInterior':
   X=packed['nodesMm'][mp];assert np.array_equal(X[I],C[idx]);assert np.array_equal(packed['elements'][elemoff:elemoff+len(T)],mp[T])
  else:
   X=W.copy();X[I]=Pa[idx];X[interior]=solve.solve(-K[interior][:,I]@X[I])
  j=jdet(X,T)/d0;bad=(j<.95)|(j>1.05);rr.append({'variant':variant,'mode':tag,'nonpositive':int((j<=0).sum()),'bandOut':int(bad.sum()),'bandOutFrac':float(vol[bad].sum()/vol.sum()),'totalVolume':float((j*vol).sum()/vol.sum()),'minJ':float(j.min()),'maxJ':float(j.max())})
 elemoff+=len(T)
print('VOLUME',json.dumps(rr),flush=True)
AT=P('/tmp/bones0800')
for id,oid in [('FMA13395','0f8acdbc40243cd51c32b74b88c07ff943d874ea'),('FMA23130','64fe01d3cde7968c55ece5efec913250e36e110f'),('FMA13322','a6a28a8836a5774ba6583e0ddb2a7ac50527bce2')]:
 b=(AT/(id+'.stl')).read_bytes();assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==oid
helper=(R/'fixed_contact0530.py').read_text();exec(compile(helper[helper.index('class Bone:'):helper.index('rows=[]')],'bone helper','exec'))
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda X:np.r_[X,X[E].mean(1),X[F].mean(1)]
p0,p1,p2=map(sample,[V,prev,C]);boneResult={}
for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
 b=Bone(fn,fr['meta']['bones'][k]);orig=np.maximum(-b.signed(p0,False),0);old=np.maximum(-b.signed(p1),0)-orig;new=np.maximum(-b.signed(p2),0)-orig
 boneResult[k]={'oldMaxAdditional':float(old.max()),'newMaxAdditional':float(new.max()),'oldOver.1':int((old>.1).sum()),'newOver.1':int((new>.1).sum()),'newViolations':int(((old<=.1)&(new>.1)).sum()),'worse':int((new>np.maximum(old,.1)+1e-6).sum())}
print('BONE',json.dumps(boneResult),flush=True)
def pair(X,V,G,self_=False):
 if not (((X.min(0)<=V.max(0))&(V.min(0)<=X.max(0))).all()):return set(),set(),0
 return enumerate_pairs(X[F],V[G],F,G,self_)
self0=details(pair(V,V,F,True),pair(C,C,F,True));self1=details(pair(prev,prev,F,True),pair(C,C,F,True));rows=[]
for n,(v,g,w)in B.items():
 p0=pair(prev,v,g);p1=pair(C,v,g);d=details(p0,p1);d['name']=n
 if d['baseIntersections']or d['candidateIntersections']or d['newUnresolved']:rows.append(d);print('PAIRS',json.dumps({k:v for k,v in d.items()if not k.endswith('Pairs')}),flush=True)
assert len(B)==110
row={'scope':'Independent exact source/actual body neighbor comparison; not release-ready','volume':rr,'bone':boneResult,'selfVersusSource':self0,'selfVersusPrevDual':self1,'rows':rows,'releaseReady':False}
(OUT/'receipt.json').write_text(json.dumps(row,indent=2));print('SUMMARY',json.dumps({'actualNewPairs':sum(x['newIntersections']for x in rows if not x['name'].startswith('source-')),'otherSourceHypothesisNewPairs':sum(x['newIntersections']for x in rows if x['name'].startswith('source-')),'self':{k:v for k,v in self0.items()if not k.endswith('Pairs')},'sha':H((OUT/'receipt.json').read_bytes())}),flush=True)
