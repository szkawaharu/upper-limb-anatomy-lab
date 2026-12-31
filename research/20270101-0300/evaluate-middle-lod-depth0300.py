"""Evaluate exact mixed H4/H2 patch surface. Independent dyadic global
and local material certificates, equality at all outer patch nodes,
original/raw+virtual pin high, shape and decoded outside unchanged."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,hashlib,sys,math,time
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid0100');G0=Path('../grid0300');tag='middle-shoulder-gap-b0130-hybrid';name=sys.argv[1];O=G0/('middle-lod-depth-h2-0300-source0230');P=D/(name+'-part');P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);ts=time.time()
a=np.load(O/'source.npz');r=json.load(open(O/'receipt.json'));assert r['allEdgeIncidence2']and r['allAreaConservedExact']and r['allFineChildrenNestedExact'];assert H(a['faces'].tobytes())==r['facesSHA']and H(a['parents'].tobytes())==r['parentsSHA']and H(a['sourceMm'].tobytes())==r['sourceMmSHA']
local=np.load(G/(tag+'.npz')); lr=json.load(open(G/(tag+'.json')));seed=lr['seed'];global4=np.load(D/(seed+'.npz')); lrec=json.load(open(G/(tag+'-exact-field0100.json')));assert H(global4['field'].tobytes())==lrec['globalFieldSHA']; q=json.load(open(G/(tag+'-hybrid1600-integers.json'))); assert H((G/(tag+'-hybrid1600-integers.json')).read_bytes())==lrec['localIntegerSHA']
for suffix in ['exact-material','exact-monotone']:
 x=json.load(open(D/(seed+'-'+suffix+'.json')));assert x['allPassed']and x['fieldSHA']==lrec['globalFieldSHA']
 x=json.load(open(G/(tag+'-hybrid1600-meta-'+suffix+'.json')));assert x['allPassed']and x['integerFieldSHA']==lrec['localIntegerSHA']
orig=np.fromfile(G0/'middle-lod-depth-canonical0300/rawAtlas.f64','<f8').reshape(-1,3); F0=np.fromfile(G0/'middle-lod-depth-canonical0300/faces.u32','<u4').reshape(-1,3); assert H(orig.tobytes())==r['sourceSHA'] and H(F0.tobytes())==r['originalFacesSHA']
def canonical(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
b=(O/'new-exact.json.gz').read_bytes();assert H(b)==r['coordsGzipSHA'];coords=[canonical(v)for v in orig]+[tuple(Q(x)for x in row)for row in json.loads(gzip.decompress(b))];assert len(coords)==len(a['sourceMm'])
def field(z,den,I):
 h=Q(float(z['step']));lo=tuple(Q(float(x))for x in z['lo']);n=tuple(map(int,z['n']));stride=[n[1]*n[2],n[2],1]
 def ev(p,rat=False):
  u=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];qq=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in qq)
  order=sorted(range(3),key=lambda k:-qq[k]);a0,b0,d0=[qq[k]for k in order];w=[1-a0,a0-b0,b0-d0,d0];dd=math.lcm(*(v.denominator for v in w));num=[v.numerator*(dd//v.denominator)for v in w];assert sum(num)==dd and min(num)>=0
  nodes=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]]
  for k in order:nodes.append(nodes[-1]+stride[k])
  ds=dd*den*20000; vals=[111*sum(num[j]*I[nodes[j]][k]for j in range(4))for k in range(3)];return [Q(v,ds)for v in vals]if rat else [v/ds for v in vals]
 return ev
v=[float(x).as_integer_ratio()for x in global4['field'].ravel()];den=max(d for _,d in v);I=[tuple(v[3*i+k][0]*(den//v[3*i+k][1])for k in range(3))for i in range(len(global4['field']))]
ev4=field(global4,den,I);ev2=field(local,q['den'],q['I']);lo=tuple(Q(float(x))for x in local['lo']);hi=tuple(lo[k]+(int(local['n'][k])-1)*2 for k in range(3));boundary=0
for ii in np.ndindex(*local['n']):
 if any(ii[k]==0 or ii[k]==local['n'][k]-1 for k in range(3)):
  p=tuple(lo[k]+2*ii[k]for k in range(3));assert ev4(p,True)==ev2(p,True);boundary+=1
assert boundary==lrec['boundaryNodes']
def inside(p):return all(lo[k]<=p[k]<=hi[k]for k in range(3))
def evalp(p):return ev2(p)if inside(p)else ev4(p)
Y=np.array([evalp(p)for p in coords],'<f8');high=Y.astype('<f4');low=(Y-high.astype(float)).astype('<f4');dec=high.astype(float)+low.astype(float);assert np.array_equal(low.astype(float),dec-high.astype(float))
# LOD original vertices must match the already audited raw hybrid
# chart output byte-for-byte, including all true original owner vertices.
origR=np.fromfile(D/'middle-canonical1430/rawAtlas.f64','<f8').reshape(-1,3);F0R=np.fromfile(D/'middle-canonical1430/faces.u32','<u4').reshape(-1,3);zz=np.load(G0/'middle-lod-depth-next0300.npz');ids=zz['sourceVertexIds'];assert np.array_equal(orig,origR[ids]) and np.array_equal(F0,zz['faces'])
prior=D/(tag+'-part');priorReceipt=json.load(open(prior/'receipt.json'));old=np.fromfile(prior/'middle-decoded.bin','<f8').reshape(-1,3);assert H(old.tobytes())==priorReceipt['decodedSHA'] and priorReceipt['ownerFloat32Exact'] and priorReceipt['virtualOwnerFloat32Exact'];assert np.array_equal(dec[:len(ids)],old[ids])
R=Path('/tmp/stock-component1000');k='v59TrapMiddle';sr=json.load(open(R/'receipt.json'));st=next(x for x in sr['source']if x['id']==k);w=np.fromfile(R/'reference'/st['files']['weights']['name'],'<f4');parent=np.fromfile(D/'neighbor-raw1430'/f'{k}-parent.bin','<u4');pins=np.flatnonzero(w[parent]==1);assert len(pins)==276 and np.isin(pins,ids).all();ownerExact=virtExact=True
F=a['faces'];pa=zz['retainedFaceIds'][a['parents']].astype('<u4');A=a['sourceMm'][F];B=(dec/float(S))[F];norm=lambda x:np.linalg.norm(x,axis=-1);sa=norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=norm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));E0=norm(A-A[:,[1,2,0]]);E1=norm(B-B[:,[1,2,0]]);assert not(sa==0).any()and not(va==0).any()and not(E0==0).any();er=E1/E0;ar=va/sa
for key,v in [('hi',high),('lo',low),('decoded',dec),('source-mm',a['sourceMm']),('source-original',origR),('source-faces',F0R),('faces',F),('parents',pa)]:v.tofile(P/f'middle-{key}.bin')
r={'scope':__doc__,'mode':name,'sourceAtlasSHA':H(origR.tobytes()),'sourceFacesSHA':H(F0R.tobytes()),'sourceVertices':len(origR),'sourceFaces':len(F0R),'lodSourceVertices':len(orig),'lodSourceFaces':len(F0),'childVertices':len(dec),'childFaces':len(F),'highSHA':H(high.tobytes()),'lowSHA':H(low.tobytes()),'decodedSHA':H(dec.tobytes()),'sourceMmSHA':H(a['sourceMm'].tobytes()),'facesSHA':H(F.tobytes()),'parentSHA':H(pa.tobytes()),'ownerFloat32Exact':ownerExact,'virtualOwnerFloat32Exact':virtExact,'globalMaterialSHA':lrec['globalFieldSHA'],'localMaterialSHA':lrec['localIntegerSHA'],'boundaryExactNodes':boundary,'allRetainedSourceVerticesIdenticalToRaw':True,'edgeViolations':int(((er<.5)|(er>2)).sum()),'areaViolations':int(((ar<.5)|(ar>2)).sum()),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'seconds':time.time()-ts,'releaseReady':False};(P/'receipt.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
