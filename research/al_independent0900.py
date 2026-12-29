"""Independent local three-source whole-body static QA, both independently conforming material interiors.
Replace the old procedural TMin/ISP, their tendons and posterior deltoid only in research scenario; remaining actual body and additional source peers separate."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
D=P('recovery1229-0730');O=P('recovery1229-0900/al-independent');Cdir=P('recovery1229-0900/al');POST=P('recovery1229-0830');A=P('recovery1229-0700/procedural');S=P('recovery1229-0430/p53');AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
R=json.load(open(A/'receipt.json'));Q=json.load(open(S/'receipt.json'));fr=next(x for x in R['frames']if x['elev']==0);qa=next(x for x in Q['source']if x['elev']==0);assert fr['meta']['bones']==qa['meta']['bones'] and fr['meta']['fullPose']==qa['meta']['fullPose']
receipt=json.load(open(Cdir/'receipt.json'));p=Cdir/'coupled-nodes.npz';assert H(p.read_bytes())==receipt['nodesSHA'];packed=np.load(p)
helper=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(helper[helper.index('class Bone:'):helper.index('rows=[]')],'bone helper','exec'))
src=P('recovery1229-0700/procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'exact pair helper','exec'))
def grad(X,T):return np.stack([X[T[:,i]]-X[T[:,0]]for i in [1,2,3]],axis=2)
def jdet(X,T):return np.linalg.det(grad(X,T))
def pair(X,F,V,G,self_=False):
 if not (((X.min(0)<=V.max(0))&(V.min(0)<=X.max(0))).all()):return set(),set(),0
 return enumerate_pairs(X[F],V[G],F,G,self_)
actual={}
for a in fr['rows']:
 n=a['name']
 if n in ['teresMinor','tendonTeresMinor','infraspinatus','tendonInfraspinatus']:continue
 f=(A/f'0-{n}-faces.u32').read_bytes();v=(A/f'0-{n}-positions.f32').read_bytes();assert H(f)==a['facesSHA'] and H(v)==a['positionsSHA'];actual[n]=(np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/s,np.frombuffer(f,'<u4').reshape(-1,3).astype(int))
for a in qa['rows']:
 n=a['id'];
 if n=='v60DeltPost':continue
 f=(S/a['faces']['file']).read_bytes();v=(S/a['positions']['file']).read_bytes();assert H(f)==a['faces']['sha'] and H(v)==a['positions']['sha'];actual[n]=(np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/s,np.frombuffer(f,'<u4').reshape(-1,3).astype(int))
peer={}
for n in ['supraspinatus','teresMajor']:
 v=(D/f'0-{n}-harmonic-dqs.f32').read_bytes();z=np.load(D/f'{n}-source.npz');peer[n]=(np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/s,z['faces'])
data={}
for n in ['teresMinor','infraspinatus','posteriorDeltoid']:
 if n=='posteriorDeltoid':
  z=np.load(POST/'map/posterior-full-source.npz');V=z['positionsMm'];F=z['faces'];Y=np.fromfile(POST/'map/posterior-raw-core2-DQS-0.f32','<f4').reshape(-1,3).astype(float)/s;pin=z['origin']|z['insertion']
 else:
  z=np.load(D/f'{n}-source.npz');V=z['source'];F=z['faces'];Y=np.fromfile(D/f'0-{n}-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s;q=np.load(D/f'{n}-bindings.npz');pin=q['origin']|q['insertion']
 raw=(Cdir/f'{n}-coupled-0.f32').read_bytes();assert H(raw)==receipt['sourceSurfaces'][n]['sha256'];C=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(C[pin],Y[pin]);data[n]={'V':V,'F':F,'DQS':Y,'C':C,'pin':pin}
out={};globaloff=0;elemoff=0
for n,d in data.items():
 V,F,Y,C,pin=[d[k]for k in ['V','F','DQS','C','pin']];offset=len(V);volume=[]
 for variant in ['boundary','volume20']:
  t=np.load(D/'tetra'/f'{variant}-tets.npz' if n=='teresMinor' else P('recovery1229-0800/infra')/f'{variant}-tets.npz' if n=='infraspinatus' else POST/'tetra'/f'original-{variant}-tets.npz');W=t['nodesMm'];T=t['elements'].astype(int);I=t['tetBoundaryIndices'];idx=t['sourceBoundaryIndices'];assert np.max(abs(W[I]-V[idx]))<1e-8
  if 'surfaceOnlyIndices' in t.files:
   assert len(np.unique(np.r_[idx,t['surfaceOnlyIndices']]))==len(V);assert np.array_equal(C[t['surfaceOnlyIndices']],Y[t['surfaceOnlyIndices']])
  d0=jdet(W,T);vol=abs(d0)/6;inv=np.linalg.inv(grad(W,T));g=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rr=np.broadcast_to(T[:,:,None],K0.shape).ravel();cc=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
  inter=np.setdiff1d(np.arange(len(W)),I);mp=np.empty(len(W),int);mp[I]=idx;mp[inter]=np.arange(offset,offset+len(inter));offset+=len(inter);mp+=globaloff
  X=packed['nodesMm'][mp];assert np.array_equal(X[I],C[idx]);assert np.array_equal(packed['elements'][elemoff:elemoff+len(T)],mp[T]);elemoff+=len(T)
  for mode in ['exact','harmonic']:
   if mode=='harmonic':
    X=W.copy();X[I]=C[idx]
    if len(inter):X[inter]=splu(K[inter][:,inter].tocsc()).solve(-K[inter][:,I]@X[I])
   j=jdet(X,T)/d0;bad=(j<.95)|(j>1.05);volume.append({'variant':variant,'mode':mode,'nonpositive':int((j<=0).sum()),'bandOut':int(bad.sum()),'badVolumeFrac':float(vol[bad].sum()/vol.sum()),'total':float((j*vol).sum()/vol.sum()),'min':float(j.min()),'max':float(j.max())})
 globaloff+=offset
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda x:np.r_[x,x[E].mean(1),x[F].mean(1)]
 p0,p1,p2=map(sample,[V,Y,C]);bones={}
 for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
  b=Bone(fn,fr['meta']['bones'][k]);base=np.maximum(-b.signed(p0,False),0);old=np.maximum(-b.signed(p1),0)-base;new=np.maximum(-b.signed(p2),0)-base;bones[k]={'oldMax':float(old.max()),'newMax':float(new.max()),'newOver.1':int((new>.1).sum()),'newViolations':int(((old<=.1)&(new>.1)).sum()),'worse':int((new>np.maximum(old,.1)+1e-6).sum())}
 selfr=details(pair(V,F,V,F,True),pair(C,F,C,F,True));r={'volume':volume,'bone':bones,'selfVersusSource':selfr,'exactPins':int(pin.sum()),'rows':[]};print('MATERIAL',n,json.dumps({k:v for k,v in r.items()if k!='rows'}),flush=True)
 for k,(v,g)in {**actual,**{'source-'+n:v for n,v in peer.items()}}.items():
  x=details(pair(Y,F,v,g),pair(C,F,v,g));x['name']=k
  if x['baseIntersections']or x['candidateIntersections']or x['newUnresolved']:r['rows'].append(x);print('NEIGHBOR',n,json.dumps({k:v for k,v in x.items()if not k.endswith('Pairs')}),flush=True)
 r['actualNew']=sum(x['newIntersections']for x in r['rows']if not x['name'].startswith('source-'));r['sourcePeerNew']=sum(x['newIntersections']for x in r['rows']if x['name'].startswith('source-'));out[n]=r
 (O/'coupled-independent-partial.json').write_text(json.dumps({'scope':'Independent local three-source whole-body static QA; separately evaluate exact material and harmonic reconstruction, source-rest vs deformed and remaining actual body.','muscles':out,'releaseReady':False},indent=2))
from itertools import combinations
mutual={}
for an,bn in combinations(data,2):
 a=data[an];b=data[bn];g0=pair(a['V'],a['F'],b['V'],b['F']);g1=pair(a['DQS'],a['F'],b['DQS'],b['F']);g2=pair(a['C'],a['F'],b['C'],b['F'])
 mutual[an+'/'+bn]={'versusSource':details(g0,g2),'versusDQS':details(g1,g2)}
res={'scope':'Independent local three-source whole-body static QA; separately evaluate exact material and harmonic reconstruction, source-rest vs deformed and remaining actual body.','muscles':out,'mutual':mutual,'releaseReady':False};(O/'coupled-independent.json').write_text(json.dumps(res,indent=2))
print('FINAL',json.dumps({'muscles':{n:{'actualNew':d['actualNew'],'sourcePeerNew':d['sourcePeerNew']}for n,d in out.items()},'mutual':{n:{k:{i:y for i,y in v.items()if not i.endswith('Pairs')}for k,v in r.items()} for n,r in mutual.items()}}),flush=True)
