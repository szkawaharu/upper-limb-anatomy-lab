"""Exact source hybrid vertices evaluated in explicit rational H4
field; owner high bytes, local shape and split decoding independently
tested. Coarse-parent material proof is in hybrid-source receipt."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,hashlib,sys,math,time
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid1500');tag=sys.argv[1]if len(sys.argv)>1 else 'middle-a105-h4-nulllocal1530';name=tag+'-hybrid1600';O=G/(name+'-source');P=D/(name+'-part');P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);ts=time.time()
z=np.load(G/(name+'-meta.npz'));a=np.load(O/'source.npz');r=json.load(open(O/'receipt.json'));assert r['allEdgeIncidence2']and r['allAreaConservedExact'];assert H(a['faces'].tobytes())==r['facesSHA']and H(a['parents'].tobytes())==r['parentsSHA']and H(a['sourceMm'].tobytes())==r['sourceMmSHA']
field=G/(name+'-integers.json');q=json.load(open(field));m=json.load(open(G/(name+'-field.json')));assert H(field.read_bytes())==m['integerFieldSHA'];den=q['den'];I=q['I'];h=Q(4);lo=[Q(float(x))for x in z['lo']];n=tuple(map(int,z['n']));stride=[n[1]*n[2],n[2],1]
for suffix in ['exact-material','exact-monotone']:
 x=json.load(open(G/(name+'-meta-'+suffix+'.json')));assert x['allPassed']and x['integerFieldSHA']==m['integerFieldSHA']
orig=np.fromfile(D/'middle-canonical1430/rawAtlas.f64','<f8').reshape(-1,3);F0=np.fromfile(D/'middle-canonical1430/faces.u32','<u4').reshape(-1,3);assert H(orig.tobytes())==r['sourceSHA'] and H(F0.tobytes())==r['originalFacesSHA']
def canonical(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
b=(O/'new-exact.json.gz').read_bytes();assert H(b)==r['coordsGzipSHA'];coords=[canonical(v)for v in orig]+[tuple(Q(x)for x in row)for row in json.loads(gzip.decompress(b))];assert len(coords)==len(a['sourceMm'])
def evalp(p):
 u=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in q)
 order=sorted(range(3),key=lambda k:-q[k]);a0,b0,d0=[q[k]for k in order];w=[1-a0,a0-b0,b0-d0,d0];dd=math.lcm(*(v.denominator for v in w));num=[v.numerator*(dd//v.denominator)for v in w];assert sum(num)==dd and min(num)>=0
 nodes=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]]
 for k in order:nodes.append(nodes[-1]+stride[k])
 ds=dd*den*20000
 return [111*sum(num[j]*I[nodes[j]][k]for j in range(4))/ds for k in range(3)]
Y=np.array([evalp(p)for p in coords],'<f8');hi=Y.astype('<f4');low=(Y-hi.astype(float)).astype('<f4');dec=hi.astype(float)+low.astype(float);assert np.array_equal(low.astype(float),dec-hi.astype(float))
R=Path('/tmp/stock-component1000');k='v59TrapMiddle';sr=json.load(open(R/'receipt.json'));st=next(x for x in sr['source']if x['id']==k);w=np.fromfile(R/'reference'/st['files']['weights']['name'],'<f4');parent=np.fromfile(D/'neighbor-raw1430'/f'{k}-parent.bin','<u4');mask=w[parent]==1;rig=next(x for x in sr['poses']if x['angle']==105)['meta']['bones']['scapula']
def target(v):return (Rotation.from_quat(rig['q']).apply(v-np.array(rig['rest'])/float(S))+np.array(rig['p'])/float(S))*float(S)
ownerExact=np.array_equal(hi[:len(orig)][mask],target(a['sourceMm'][:len(orig)][mask]).astype('<f4'))
C=np.fromfile(R/'reference'/st['files']['rest']['name'],'<f4').reshape(-1,3);Cp=C[w==1];virt=np.array([evalp([Q(float(x))/S for x in v])for v in Cp]);virtExact=np.array_equal(virt.astype('<f4'),target(Cp.astype(float)/float(S)).astype('<f4'));assert ownerExact and virtExact
F=a['faces'];pa=a['parents'];A=a['sourceMm'][F];B=(dec/float(S))[F];norm=lambda x:np.linalg.norm(x,axis=-1);sa=norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=norm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));E0=norm(A-A[:,[1,2,0]]);E1=norm(B-B[:,[1,2,0]]);assert not(sa==0).any()and not(va==0).any()and not(E0==0).any();er=E1/E0;ar=va/sa
for key,v in [('hi',hi),('lo',low),('decoded',dec),('source-mm',a['sourceMm']),('source-original',orig),('source-faces',F0),('faces',F),('parents',pa)]:v.tofile(P/f'middle-{key}.bin')
r={'scope':__doc__,'mode':name,'sourceAtlasSHA':H(orig.tobytes()),'sourceFacesSHA':H(F0.tobytes()),'sourceVertices':len(orig),'sourceFaces':len(F0),'childVertices':len(dec),'childFaces':len(F),'highSHA':H(hi.tobytes()),'lowSHA':H(low.tobytes()),'decodedSHA':H(dec.tobytes()),'sourceMmSHA':H(a['sourceMm'].tobytes()),'facesSHA':H(F.tobytes()),'parentSHA':H(pa.tobytes()),'ownerFloat32Exact':ownerExact,'virtualOwnerFloat32Exact':virtExact,'edgeViolations':int(((er<.5)|(er>2)).sum()),'areaViolations':int(((ar<.5)|(ar>2)).sum()),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'seconds':time.time()-ts,'releaseReady':False};(P/'receipt.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
