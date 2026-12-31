"""Exactly evaluate disjoint H6 and H3 patches in same H24 parent.
Preserve all existing decoded vertices in unchanged second-patch baseline;
compare owner vertices and full surface shape. Research only."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,hashlib,json,gzip,sys,time,math
D=Path('../grid1400');G=Path('../grid0100');G0=Path('../grid0300');P=G0/'upper-lod-depth2-h3-0300-source0230';tag='upper-contact-h3-bidirectional-b0130';name=sys.argv[1];O=D/(name+'-part');O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);ts=time.time()
seed='trap-ambient-h24-p001-w0-boneguard-neighbor';old='upper135-local-h6-transfer1800';q=json.load(open(P/'receipt.json'));a=np.load(P/'source.npz');X0=np.fromfile(G0/'upper-lod-depth2-canonical0300/trap-rest-mm.f64','<f8').reshape(-1,3);F0=np.fromfile(G0/'upper-lod-depth2-canonical0300/trap-faces.u32','<u4').reshape(-1,3);C=np.fromfile(D/'trap/trap-owner.u8','u1');assert H(X0.tobytes())==q['sourceSHA']and H(F0.tobytes())==q['originalFacesSHA'];b=(P/'new-exact.json.gz').read_bytes();assert H(b)==q['coordsGzipSHA'];raw=[tuple(Q(float(v))for v in r)for r in X0]+[tuple(Q(v)for v in r)for r in json.loads(gzip.decompress(b))]
X=a['sourceMm'];F=a['faces'];pa=a['parents'];assert len(raw)==len(X)and H(F.tobytes())==q['facesSHA']and H(pa.tobytes())==q['parentsSHA']
z=np.load(D/(seed+'.npz'));q0=[float(v).as_integer_ratio()for v in z['field'].ravel()];d0=max(d for _,d in q0);I0=[tuple(q0[3*i+k][0]*(d0//q0[3*i+k][1])for k in range(3))for i in range(len(z['field']))]
def config(z,I,d):
 lo=tuple(Q(float(v))for v in z['lo']);n=tuple(map(int,z['n']));h=Q(float(z['step']));hi=tuple(lo[k]+h*(n[k]-1)for k in range(3));return lo,n,h,hi,I,d
p0=config(z,I0,d0);ps=[]
for k in [old,tag]:
 t=np.load(G/(k+'.npz'));f=G/(k+'-hybrid1600-integers.json');r=json.load(open(f));pr=json.load(open(G/(k+'-rational-receipt0100.json')));assert H(f.read_bytes())==pr['localIntegerSHA'] and pr['globalFieldSHA']==H(z['field'].tobytes());ps.append(config(t,r['I'],r['den']))
 assert pr['ownerSupportFixed']
 for suffix in ['exact-material','exact-monotone']:
  p=(G/(k+'-hybrid1600-meta-'+suffix+'.json'))if k==tag else Path('research/20261231-1800')/(k+'-hybrid1600-meta-'+suffix+'.json')
  qq=json.load(open(p));assert qq['allPassed'] and qq['integerFieldSHA']==pr['localIntegerSHA']
for suffix in ['exact-material','exact-monotone']:
 qq=json.load(open(D/(seed+'-'+suffix+'.json')));assert qq['allPassed'] and qq['fieldSHA']==H(z['field'].tobytes())
def coord(p,c,rat=False):
 lo,n,h,_,I,den=c;u=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in q);order=sorted(range(3),key=lambda k:-q[k]);w=[1-q[order[0]],q[order[0]]-q[order[1]],q[order[1]]-q[order[2]],q[order[2]]];d=math.lcm(*(v.denominator for v in w));w=[v.numerator*(d//v.denominator)for v in w];j=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]];stride=[n[1]*n[2],n[2],1]
 for k in order:j.append(j[-1]+stride[k])
 v=[111*sum(w[i]*I[j[i]][k]for i in range(4))for k in range(3)];den=d*den*20000
 return [Q(x,den)for x in v]if rat else [x/den for x in v]
bd=0
for c in ps:
 lo,n,h,hi,_,_=c
 for i in np.ndindex(*n):
  if any(i[k]==0 or i[k]==n[k]-1 for k in range(3)):
   p=tuple(lo[k]+h*i[k]for k in range(3));assert coord(p,c,True)==coord(p,p0,True);bd+=1
def inside(p,c):return all(c[0][k]<=p[k]<=c[3][k]for k in range(3))
Y=np.empty((len(raw),3),'<f8');in2=np.zeros(len(raw),bool)
for i,p in enumerate(raw):
 a1=inside(p,ps[0]);a2=inside(p,ps[1]);assert not(a1 and a2);in2[i]=a2;Y[i]=coord(p,ps[1]if a2 else ps[0]if a1 else p0)
hi=Y.astype('<f4');lo=(Y-hi.astype(float)).astype('<f4');dec=hi.astype(float)+lo.astype(float);assert np.array_equal(dec-hi.astype(float),lo.astype(float))
# All retained original historical vertices must be byte-identical to
# the exact evaluated raw H24/H6/H3 chart, all true pin IDs retained.
pr0=D/(tag+'-part');rr0=json.load(open(pr0/'receipt.json'));V=np.fromfile(pr0/'trap-decoded.bin','<f8').reshape(-1,3);assert H(V.tobytes())==rr0['decodedSHA']and rr0['ownerFloat32Exact']
Z=np.load(G0/'upper-lod-depth2-0300.npz');ids=Z['sourceVertexIds'];Xorig=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);Forig=np.fromfile(D/'trap/trap-faces.u32','<u4').reshape(-1,3);assert np.array_equal(Xorig[ids],X0)and np.array_equal(F0,Z['faces'])
assert np.array_equal(dec[:len(ids)],V[ids])and np.isin(np.flatnonzero(C!=0),ids).all();pa=Z['retainedFaceIds'][pa].astype('<u4')
norm=lambda x:np.linalg.norm(x,axis=-1);A=X[F];B=(dec/float(S))[F];sa=norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=norm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));E0=norm(A-A[:,[1,2,0]]);E1=norm(B-B[:,[1,2,0]]);assert (E0>0).all()and(sa>0).all()and(va>0).all();er=E1/E0;ar=va/sa
for k,v in [('hi',hi),('lo',lo),('decoded',dec),('source-mm',X),('source-original',Xorig),('source-faces',Forig),('faces',F),('parents',pa)]:v.tofile(O/f'trap-{k}.bin')
rc=dict(scope=__doc__,mode=name,sourceSHA=H(Xorig.tobytes()),sourceFacesSHA=H(Forig.tobytes()),sourceParents=len(Forig),lodSourceFaces=len(F0),lodSourceVertices=len(X0),vertices=len(X),childFaces=len(F),highSHA=H(hi.tobytes()),lowSHA=H(lo.tobytes()),decodedSHA=H(dec.tobytes()),sourceMmSHA=H(X.tobytes()),facesSHA=H(F.tobytes()),parentSHA=H(pa.tobytes()),ownerFloat32Exact=True,boundaryExactNodes=bd,allRetainedSourceVerticesIdenticalToRaw=True,sourceClosedEdgeIncidence2=True,edgeViolations=int(((er<.5)|(er>2)).sum()),areaViolations=int(((ar<.5)|(ar>2)).sum()),edgeRange=[float(er.min()),float(er.max())],areaRange=[float(ar.min()),float(ar.max())],seconds=time.time()-ts,releaseReady=False);(O/'receipt.json').write_text(json.dumps(rc,indent=2));print(rc,flush=True)
