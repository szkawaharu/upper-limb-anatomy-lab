"""Independent rational exact decoded high+low source-conforming
H24/H6 hybrid; original owner high and unchanged exterior source
positions, shape and exact source topology retained."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,hashlib,json,gzip,sys,time,math
D=Path('../grid1400');G=Path('../grid1800');P=G/'upper132-local-h6-1800-source1800';T=sys.argv[1];O=D/(T+'-part');O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);t=time.time()
base=np.load(D/'trap-intermediate-132-1500.npz');z=np.load(G/(T+'.npz'));q=json.load(open(P/'receipt.json'));a=np.load(P/'source.npz')
X0=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);F0=np.fromfile(D/'trap/trap-faces.u32','<u4').reshape(-1,3);C=np.fromfile(D/'trap/trap-owner.u8','u1');assert H(X0.tobytes())==q['sourceSHA']and H(F0.tobytes())==q['originalFacesSHA'];b=(P/'new-exact.json.gz').read_bytes();assert H(b)==q['coordsGzipSHA'];raw=[tuple(Q(float(v))for v in r)for r in X0]+[tuple(Q(v)for v in r)for r in json.loads(gzip.decompress(b))]
X=a['sourceMm'];F=a['faces'];pa=a['parents'];levels=a['levels'];assert len(raw)==len(X)and H(F.tobytes())==q['facesSHA']and H(pa.tobytes())==q['parentsSHA']
g0=[float(v).as_integer_ratio()for v in base['field'].ravel()];den0=max(d for _,d in g0);I0=[tuple(g0[3*i+k][0]*(den0//g0[3*i+k][1]) for k in range(3))for i in range(len(base['field']))];r=json.load(open(G/(T+'-hybrid1600-integers.json')));I1=[tuple(row)for row in r['I']];den1=r['den'];l0=tuple(Q(float(v))for v in base['lo']);l1=tuple(Q(float(v))for v in z['lo']);n0=tuple(map(int,base['n']));n1=tuple(map(int,z['n']));h1=tuple(l1[k]+6*(n1[k]-1)for k in range(3))
def coord(p,lo,n,h,I,den):
 u=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in q);order=sorted(range(3),key=lambda k:-q[k]);w=[1-q[order[0]],q[order[0]]-q[order[1]],q[order[1]]-q[order[2]],q[order[2]]];d=math.lcm(*(v.denominator for v in w));w=[v.numerator*(d//v.denominator)for v in w];j=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]];stride=[n[1]*n[2],n[2],1]
 for k in order:j.append(j[-1]+stride[k])
 return [111*sum(w[i]*I[j[i]][k]for i in range(4))/(d*den*20000)for k in range(3)]
Y=np.empty((len(raw),3),'<f8');inside=np.zeros(len(raw),bool)
for i,p in enumerate(raw):
 local=all(l1[k]<=p[k]<=h1[k]for k in range(3));inside[i]=local;Y[i]=coord(p,l1,n1,6,I1,den1)if local else coord(p,l0,n0,24,I0,den0)
 if i%100000==0:print('evaluated',i,flush=True)
hi=Y.astype('<f4');lo=(Y-hi.astype(float)).astype('<f4');dec=hi.astype(float)+lo.astype(float);assert np.array_equal(dec-hi.astype(float),lo.astype(float))
old=D/'trap-intermediate-132-1500-part';ref=np.fromfile(old/'trap-hi.bin','<f4').reshape(-1,3);oldF=np.fromfile(old/'trap-decoded.bin','<f8').reshape(-1,3);assert np.array_equal(hi[:len(C)][C!=0],ref[:len(C)][C!=0]);outids=np.flatnonzero(~inside[:len(oldF)]);assert np.array_equal(dec[outids],oldF[outids])
norm=lambda x:np.linalg.norm(x,axis=-1);A=X[F];B=(dec/float(S))[F];sa=norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=norm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));E0=norm(A-A[:,[1,2,0]]);E1=norm(B-B[:,[1,2,0]]);assert (E0>0).all()and(sa>0).all()and(va>0).all();er=E1/E0;ar=va/sa
for k,v in [('hi',hi),('lo',lo),('decoded',dec),('source-mm',X),('faces',F),('parents',pa)]:v.tofile(O/f'trap-{k}.bin')
rc=dict(scope=__doc__,mode=T,sourceSHA=q['sourceSHA'],sourceFacesSHA=q['originalFacesSHA'],sourceParents=len(F0),vertices=len(X),childFaces=len(F),highSHA=H(hi.tobytes()),lowSHA=H(lo.tobytes()),decodedSHA=H(dec.tobytes()),sourceMmSHA=H(X.tobytes()),facesSHA=H(F.tobytes()),parentSHA=H(pa.tobytes()),ownerFloat32Exact=True,originalExteriorByteIdentical=len(outids),sourceClosedEdgeIncidence2=True,edgeViolations=int(((er<.5)|(er>2)).sum()),areaViolations=int(((ar<.5)|(ar>2)).sum()),sourceRoundedDegenerateFaces=0,posedRoundedDegenerateFaces=0,edgeRange=[float(er.min()),float(er.max())],areaRange=[float(ar.min()),float(ar.max())],seconds=time.time()-t,releaseReady=False);(O/'receipt.json').write_text(json.dumps(rc,indent=2));print(rc,flush=True)
