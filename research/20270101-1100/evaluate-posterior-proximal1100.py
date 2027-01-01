"""Evaluate exact H6/H3 local deltoid chart; preserve true raw and virtual
owners, every exterior H6 node and exact patch boundary. Baseline prolongation
must reproduce H6 even within the patch. Finite research only."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,hashlib,sys,math,time
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid1100');R=Path('/tmp/stock-component1000');P=Path('../grid1500/deltoid-raw');tag=sys.argv[1];source='deltoid-humerus-localh3-base-b0400';O=G/'proximal-ci';W=G/(tag+'-parts');W.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);ts=time.time()
a=np.load(O/'source.npz');r=json.load(open(O/'receipt.json'));assert r['allEdgeIncidence2']and r['allAreaConservedExact']and r['allFineChildrenNestedExact']
assert H((O/'source.npz').read_bytes())==r['arraySHA']; prior=np.load('../grid0400/deltoid-humerus-localh3-base-b0400-source0400/source.npz'); assert np.array_equal(a['parents'],prior['parents'][a['priorHybridChildren']]) and np.array_equal(a['h6Children'],prior['h6Children'][a['priorHybridChildren']]) and len(np.unique(a['priorHybridChildren']))==len(prior['faces']); assert np.array_equal(a['sourceMm'][:len(prior['sourceMm'])],prior['sourceMm']); assert H(a['priorHybridChildren'].tobytes())==r['priorHybridChildrenSHA']
for k,n in [('faces','facesSHA'),('parents','parentsSHA'),('sourceMm','sourceMmSHA'),('levels','levelsSHA'),('h6Children','h6ChildrenSHA')]:assert H(a[k].tobytes())==r[n]
local=np.load(G/(tag+'.npz'));lr=json.load(open(G/(tag+'.json')));seed=lr['seed'];repo=Path('research/20270101-0400');coarse=np.load(repo/(seed+'.npz'));lrec=lr
assert H(coarse['field'].tobytes())==lrec['globalFieldSHA']
b=(G/(tag+'-hybrid1600-integers.json')).read_bytes();q=json.loads(b);assert H(b)==lrec['integerFieldSHA']
for suffix in ['exact-material','exact-monotone']:
 x=json.load(open(repo/(seed+'-'+suffix+'.json')));assert x['allPassed']and x['fieldSHA']==lrec['globalFieldSHA']
 x=json.load(open(G/(tag+'-hybrid1600-meta-'+suffix.replace('monotone','monotone')+'.json')));assert x['allPassed']and x['integerFieldSHA']==lrec['integerFieldSHA']
C=D/'shared-midpost-canonical2100';orig=np.fromfile(C/'rawAtlas.f64','<f8').reshape(-1,3);F0=np.fromfile(C/'faces.u32','<u4').reshape(-1,3);assert H(orig.tobytes())==r['sourceSHA']and H(F0.tobytes())==r['originalFacesSHA']
def canonical(v):
 x,y,z=[Q(float(x))for x in v];return (-(x+14),Q(17,10)/S+z-1341,y+72+Q(2,25)/S)
b=(O/'new-exact.json.gz').read_bytes();assert H(b)==r['coordsGzipSHA'];coords=[canonical(v)for v in orig]+[tuple(Q(x)for x in row)for row in json.loads(gzip.decompress(b))];assert len(coords)==len(a['sourceMm'])
def field(z,den,I):
 h=Q(float(z['step']));lo=tuple(Q(float(x))for x in z['lo']);n=tuple(map(int,z['n']));stride=[n[1]*n[2],n[2],1]
 def ev(p,rat=False):
  u=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];qq=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in qq)
  order=sorted(range(3),key=lambda k:-qq[k]);a0,b0,d0=[qq[k]for k in order];w=[1-a0,a0-b0,b0-d0,d0];dd=math.lcm(*(v.denominator for v in w));num=[v.numerator*(dd//v.denominator)for v in w];assert sum(num)==dd and min(num)>=0
  nodes=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]]
  for k in order:nodes.append(nodes[-1]+stride[k])
  ds=dd*den*20000;vals=[111*sum(num[j]*I[nodes[j]][k]for j in range(4))for k in range(3)];return [Q(v,ds)for v in vals]if rat else [v/ds for v in vals]
 return ev
v=[float(x).as_integer_ratio()for x in coarse['field'].ravel()];den=max(d for _,d in v);I=[tuple(v[3*i+k][0]*(den//v[3*i+k][1])for k in range(3))for i in range(len(coarse['field']))]
ev6=field(coarse,den,I);ev3=field(local,q['den'],q['I']);lo=tuple(Q(float(x))for x in local['lo']);hi=tuple(lo[k]+(int(local['n'][k])-1)*3 for k in range(3));boundary=0
for ii in np.ndindex(*local['n']):
 if any(ii[k]==0 or ii[k]==local['n'][k]-1 for k in range(3)):
  p=tuple(lo[k]+3*ii[k]for k in range(3));assert ev6(p,True)==ev3(p,True);boundary+=1
assert boundary==lrec['boundaryNodes']
def inside(p):return all(lo[k]<=p[k]<=hi[k]for k in range(3))
d3=np.load(repo/(source+'.npz'));di=json.load(open(repo/(source+'-hybrid0400-integers.json')));dlo=tuple(Q(float(x))for x in d3['lo']);dhi=tuple(dlo[k]+3*(int(d3['n'][k])-1)for k in range(3));assert any(hi[k]<dlo[k]or lo[k]>dhi[k]for k in range(3))
evdist=field(d3,di['den'],di['I']);assert H((repo/(source+'-hybrid0400-integers.json')).read_bytes())==json.load(open(repo/(source+'-exact-field0400.json')))['localIntegerSHA']
def inDist(p):return all(dlo[k]<=p[k]<=dhi[k]for k in range(3))
def evalp(p):
 if inside(p):return ev3(p)
 if inDist(p):
  d=evdist(p,True);assert d==ev6(p,True);return [float(x)for x in d]
 return ev6(p)
Y=np.array([evalp(p)for p in coords],'<f8');high=Y.astype('<f4');low=(Y-high.astype(float)).astype('<f4');dec=high.astype(float)+low.astype(float);assert np.array_equal(low.astype(float),dec-high.astype(float))
mask=np.array([inside(p)for p in coords]);base=np.array([ev6(p)for p in coords],'<f8');bh=base.astype('<f4');bl=(base-bh.astype(float)).astype('<f4');bd=bh.astype(float)+bl.astype(float)
assert np.array_equal(dec[~mask],bd[~mask]);changed=int(np.any(dec!=bd,axis=1).sum())
if tag=='posterior-proximal-h3-base1030':assert changed==0
sr=json.load(open(R/'receipt.json'));rig=next(x for x in sr['poses']if x['angle']==135)['meta']['bones']
def tx(k,X):
 r=rig[k];return Rotation.from_quat(r['q']).apply(X-np.array(r['rest'])/float(S))+np.array(r['p'])/float(S)
rows=[];F=a['faces'];pa=a['parents'];src=a['sourceMm'];norm=lambda x:np.linalg.norm(x,axis=-1)
for rg in json.load(open(C/'manifest.json'))['ranges']:
 k=rg['id'];s0,e0=rg['vertexStart'],rg['vertexEnd'];pf0,pf1=rg['faceStart'],rg['faceEnd'];sel=(pa>=pf0)&(pa<pf1);ids=np.union1d(np.arange(s0,e0),np.unique(F[sel]));f=np.searchsorted(ids,F[sel]).astype('<u4');p=(pa[sel]-pf0).astype('<u4');assert np.array_equal(ids[:e0-s0],np.arange(s0,e0))and (ids[e0-s0:]>=len(orig)).all()
 st=next(x for x in sr['source']if x['id']==k);b=(R/'reference'/st['files']['weights']['name']).read_bytes();assert H(b)==st['files']['weights']['sha'];w=np.frombuffer(b,'<f4');parent=np.fromfile(P/f'{k}-parent.bin','<u4');own=np.where(w[parent]==0,1,np.where(w[parent]==1,3,0))
 rawfaces=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);X=src[ids];Y=dec[ids];target=src[s0:e0].copy()
 target[own==1]=tx('scapula',target[own==1]);target[own==3]=tx('humerus',target[own==3])
 exact=np.array_equal(high[s0:e0][own!=0],(target[own!=0]*float(S)).astype('<f4'));assert exact,k
 b=(R/'reference'/st['files']['rest']['name']).read_bytes();assert H(b)==st['files']['rest']['sha'];vp=np.frombuffer(b,'<f4').reshape(-1,3)
 virt=True;virtRational=True;virtRows=[]
 component=Path('research/20261231-1000/component-grid1000.py').read_text();exec(component[component.index('def weights('):component.index('def locks(')])
 for ow,bone in [(0,'scapula'),(1,'humerus')]:
  pts=vp[w==ow];vals=np.array([evalp([Q(float(x))/S for x in v])for v in pts]).reshape(-1,3)
  want=(tx(bone,pts.astype(float)/float(S))*float(S)).astype('<f4')
  proxy=[tuple(Q(float(x))/S for x in v) for v in pts];assert not any(inside(v) for v in proxy)
  baseVals=np.array([ev6(v) for v in proxy]).reshape(-1,3);assert np.array_equal(vals,baseVals)
  ratErr=int(np.any(vals.astype('<f4')!=want,axis=1).sum())
  ij,bw=weights(pts.astype(float)/float(S),coarse['lo'],coarse['n'],float(coarse['step']))
  prior=np.einsum('ij,ijk->ik',bw,coarse['field'][ij]);priorOK=bool(np.array_equal((prior*float(S)).astype('<f4'),want))
  virt &= priorOK;virtRational &= ratErr==0
  virtRows.append(dict(owner=bone,points=len(pts),sameAsCoarseExact=True,priorFloatGate=priorOK,rationalTargetMismatches=ratErr,maxRationalTargetDifferenceMm=float(np.max(np.abs(vals.astype('<f4').astype(float)-want.astype(float)),initial=0)/float(S))))
 print(k,'virtual owner',virtRows,flush=True)
 assert virt,k
 A=X[f];B=Y[f]/float(S);sa=norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=norm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));E0=norm(A-A[:,[1,2,0]]);E1=norm(B-B[:,[1,2,0]]);assert not(sa==0).any() and not(va==0).any() and not(E0==0).any()
 er=E1/E0;ar=va/sa;assert np.array_equal(np.unique(p),np.arange(len(rawfaces)))
 original=orig[s0:e0];rec=dict(id=k,sourceWorldOrMmSHA=H(original.tobytes()),sourceUnits='atlas',sourceFacesSHA=H(rawfaces.tobytes()),sourceRawVertices=len(own),sourceRawFaces=len(rawfaces),childVertices=len(ids),childFaces=len(f),sourceOwnerPins=int((own!=0).sum()),ownerFloat32Exact=exact,virtualOwnerFloat32Exact=bool(virt),virtualOwnerRationalTargetExact=bool(virtRational),virtualOwnerDetails=virtRows,virtualOwnerPins=int(((w==0)|(w==1)).sum()),edgeViolations=int(((er<.5)|(er>2)).sum()),areaViolations=int(((ar<.5)|(ar>2)).sum()),edgeRange=[float(er.min()),float(er.max())],areaRange=[float(ar.min()),float(ar.max())],decodedSHA=H(Y.tobytes()),highSHA=H(high[ids].tobytes()),lowSHA=H(low[ids].tobytes()),facesSHA=H(f.tobytes()),parentSHA=H(p.tobytes()),sourceMmSHA=H(X.tobytes()),releaseReady=False)
 for key,Z in [('source-mm',X),('source-original',original),('source-faces',rawfaces),('decoded',Y),('hi',high[ids]),('lo',low[ids]),('faces',f),('parents',p),('owner',own)]:Z.tofile(W/f'{k}-{key}.bin')
 rows.append(rec);print(k,rec['childFaces'],rec['edgeViolations'],rec['areaViolations'],exact,virt,flush=True)
proof=dict(scope=__doc__,tag=tag,seed=seed,fieldSHA=lrec['globalFieldSHA'],localIntegerSHA=lrec['integerFieldSHA'],boundaryNodes=boundary,exteriorVertices=int((~mask).sum()),allOutsideExact=True,changedFromCoarseVertices=changed,rows=rows,allShapeAndOwnersPassed=all(not x['edgeViolations']and not x['areaViolations']and x['ownerFloat32Exact']and x['virtualOwnerFloat32Exact']for x in rows),seconds=time.time()-ts,allRationalVirtualTargetsExact=all(x['virtualOwnerRationalTargetExact'] for x in rows),releaseReady=False)
(W/'receipt.json').write_text(json.dumps(proof,indent=2));print(proof,flush=True)
assert proof['allShapeAndOwnersPassed']
