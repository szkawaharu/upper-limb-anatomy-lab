"""Exact rational per-component source partition mapping, with original
global IDs preserved, independent material and monotone certificates,
binary split buffer identity and same original pin F32 coordinates.
This component alone is NOT the complete LAT surface or accepted body."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,time
from fractions import Fraction as Q
from functools import lru_cache
import importlib.util
H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);c=int(sys.argv[1]);p0=Path(sys.argv[2]);q=json.load(open(p0.with_suffix('.json')));z=np.load(p0);mode=q['mode'];groups=q.get('sourceGroups',[c]);assert c in groups and q['group']==c and sorted(set(groups))==groups;key='-'.join(map(str,groups));Y=z['field'];assert q['reached']==1 and H(p0.read_bytes())==q['fileSHA'] and H(Y.tobytes())==q['fieldSHA']
m=json.load(open(p0.with_name(p0.stem+'-exact-material.json')));n=json.load(open(p0.with_name(p0.stem+'-exact-local-monotone.json')));assert m['allPassed']and n['allPassed']and not n['ambientGlobalMonotoneCertified'] and n['retainedSHA']==H(z['retained'].tobytes()) and m['fieldSHA']==n['fieldSHA']==q['fieldSHA'];assert mode!='slide'or q['guardedProximityPass']
part=Path('../grid0700')/('component-source-g'+key+'-h'+str(float(z['step']))+'-'+H(z['lo'].tobytes())[:12]);P=part/'original';M=json.load(open(P/'manifest.json'));ids0=np.load(P/'global-ids.npz');I=ids0['globalVertices'];J=ids0['globalParents'];assert np.array_equal(I,z['sourceIndices'])and H(I.tobytes())==M['globalVertexSHA']and H(J.tobytes())==M['globalParentSHA']
def rd(k):
 a=M['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X0=rd('sourceFloat32');F0=rd('faces');N0=len(X0);a=np.load(part/'component-source-partition16-1000.npz');r=json.load(open(part/'component-source-partition16-1000.json'));F=a['faces'];parent=a['parent'];tk=a['tet'];assert H(F.tobytes())==r['facesSHA']and H(parent.tobytes())==r['parentsSHA']and H(tk.tobytes())==r['tetSHA'];newb=(part/'component-source-partition16-1000-exact.json.gz').read_bytes();assert H(newb)==r['exactCoordinatesGzipSHA'];new=json.loads(gzip.decompress(newb));assert H(gzip.decompress(newb))==r['exactCoordinatesDecodedSHA'];assert len(new)+N0==len(a['source']) and np.array_equal(a['source'][:N0],X0)
out=Path('../grid0700')/(p0.stem+'-part');out.mkdir(exist_ok=True);lock=out/'evaluate0730.lock';import atexit
for k in range(1000):
 try:lock.mkdir();break
 except FileExistsError:time.sleep(1)
else:raise RuntimeError('evaluate lock not released')
atexit.register(lock.rmdir)
if (out/'receipt.json').exists():
 old=json.load(open(out/'receipt.json'));assert old['fieldSHA']==q['fieldSHA'] and old.get('sourceGroups',[c])==groups;assert all(H((out/(nm+'.bin')).read_bytes())==old[sha] for nm,sha in [('source-mm','sourceMmSHA'),('hi','highSHA'),('lo','lowSHA'),('decoded','decodedSHA'),('faces','facesSHA'),('parents','globalParentsSHA')]);print('VERIFIED EVALUATION REUSE',out,flush=True);sys.exit(0)
N=len(a['source']);nv=tuple(map(int,z['n']));lo=tuple(Q.from_float(float(x))for x in z['lo']);h=Q.from_float(float(z['step']));assert np.array_equal(a['origin'],z['lo'])and float(a['step'])==float(h)
rat=[float(x).as_integer_ratio()for x in Y.ravel()];den=max(d for _,d in rat);assert all(den%d==0 for _,d in rat);YI=[tuple(rat[3*i+k][0]*(den//rat[3*i+k][1])for k in range(3))for i in range(len(Y))]
@lru_cache(None)
def coord(i):
 return tuple(Q.from_float(float(x))/S for x in X0[i])if i<N0 else tuple(Q(x)for x in new[i-N0])
def encode(i):
 v=coord(i);u=[(v[k]-lo[k])/h for k in range(3)];cell=[min(nv[k]-2,int(u[k]//1))for k in range(3)];f=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in f)
 order=sorted(range(3),key=lambda k:-f[k]);a,b,d=[f[k]for k in order];w=(1-a,a-b,b-d,d);j=cell.copy();nodes=[np.ravel_multi_index(j,nv)]
 for ax in order:j=j.copy();j[ax]+=1;nodes.append(np.ravel_multi_index(j,nv))
 return [float(x)for x in v],[float(sum(w[j]*YI[nodes[j]][k]for j in range(4))*S/den)for k in range(3)]
start=time.time();X=np.empty((N,3),'<f8');Z=X.copy()
for i in range(N):X[i],Z[i]=encode(i)
origin=np.array(a['origin']);cells=tk[:,:3];orders=np.array(np.unravel_index(tk[:,3],(3,3,3))).T;assert np.all(cells>=0)and np.all(np.sort(orders,axis=1)==np.arange(3))
U=((X-origin)/float(h))[F]-cells[:,None,:];V=np.take_along_axis(U,orders[:,None,:],2);mar=np.concatenate([U,1-U,V[:,:,:-1]-V[:,:,1:]],2);assert mar.min()>-2e-11
near=np.any(mar<2e-11,axis=2)
@lru_cache(None)
def check(i,k,o):
 v=coord(i);u=tuple((v[j]-lo[j])/h-k[j]for j in range(3));return all(0<=x<=1 for x in u)and u[o[0]]>=u[o[1]]>=u[o[2]]
for j,i in zip(*np.nonzero(near)):assert check(int(F[j,i]),tuple(map(int,cells[j])),tuple(map(int,orders[j])))
assert z['retained'][tuple(cells.T)].all()and z['boundary'][tuple(cells.T)].all()
hi=Z.astype('<f4');low=(Z-hi.astype(float)).astype('<f4');dec=hi.astype(float)+low.astype(float);assert np.all(low.astype(float)-(dec-hi.astype(float))==0)
# Check original true owner exact encoding against independently measured rigid rig.
sp=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(sp);sp.loader.exec_module(g);ss=np.isin(g.grp[g.ids],groups)&((g.owners!=1)if mode=='slide'else True);pin=g.ids[ss];po=g.owners[ss];ix=np.searchsorted(I,pin);assert np.array_equal(I[ix],pin)
want=g.X0[pin].copy()
for k in [0,1,2]:
 mask=po==k;want[mask]=(g.transform(g.X[pin[mask]],k,g.rigs[135])*g.S).astype('<f4')
assert np.array_equal(hi[ix],want)
E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,cnt=np.unique(E,axis=0,return_counts=True);assert np.all(cnt==2)
Nrm=lambda a:np.linalg.norm(a,axis=-1);A=X[F];B=(dec/float(S))[F];sa=Nrm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=Nrm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));e0=Nrm(A-A[:,[1,2,0]]);e1=Nrm(B-B[:,[1,2,0]]);er=e1/e0;ar=va/sa;assert np.all(np.isfinite(er))and np.all(np.isfinite(ar))
out=Path('../grid0700')/(p0.stem+'-part');out.mkdir(exist_ok=True);gp=J[parent].astype('<u4')
for k,v in [('source-mm',X),('hi',hi),('lo',low),('decoded',dec),('faces',F),('parents',gp)]:v.tofile(out/(k+'.bin'))
r=dict(scope=__doc__,group=c,sourceGroups=groups,mode=mode,ambientGlobalMonotoneCertified=False,localRetainedMonotoneCertified=True,fieldSHA=q['fieldSHA'],sourceVertices=N0,sourceParents=len(J),childVertices=N,childFaces=len(F),sourceMmSHA=H(X.tobytes()),highSHA=H(hi.tobytes()),lowSHA=H(low.tobytes()),decodedSHA=H(dec.tobytes()),facesSHA=H(F.tobytes()),globalParentsSHA=H(gp.tobytes()),originalPinCount=len(pin),ownerFloat32Exact=True,nearBoundaryExactChecks=int(near.sum()),sourceChildTetraCoverage=True,closedIncidence2=True,edgeViolations=int(((er<.5)|(er>2)).sum()),areaViolations=int(((ar<.5)|(ar>2)).sum()),edgeRange=[float(er.min()),float(er.max())],areaRange=[float(ar.min()),float(ar.max())],seconds=time.time()-start,releaseReady=False)
(out/'receipt.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
