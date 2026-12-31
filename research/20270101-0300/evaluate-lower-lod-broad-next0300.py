"""Evaluate an exact source-conforming display LOD under the same
piecewise-affine chart as the raw authoritative material. No standalone
fan deformation, pin reassignment, clinical or release claim."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,hashlib,math,sys,time
D=Path('../grid1400');G=Path('../grid0300');P=G/'lower-lod-broad-next-canonical0300';rawP=Path('../grid0200/lower-raw');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);tag=sys.argv[1];seed=sys.argv[2];O=D/(tag+'-part');O.mkdir(exist_ok=True);ts=time.time()
z=np.load(D/(seed+'.npz'));h=Q(float(z['step']));lo=tuple(Q(float(x))for x in z['lo']);n=tuple(map(int,z['n']));assert h==16
M=json.load(open(P/'manifest.json'));p=G/'lower-lod-broad-next-canonical-partition-h16-p000';stem='lower-lod-broad-next-canonical-partition0300';r=json.load(open(p/(stem+'.json')));a=np.load(p/(stem+'.npz'))
def rd(k):
 q=M['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
X=rd('sourceFloat32');F0=rd('faces');ids=rd('rawVertexIds');pa0=rd('rawParentIds');F=a['faces'];pa=a['parent'];tet=a['tet'];assert H(X.tobytes())==r['sourceSHA']and H(F.tobytes())==r['facesSHA']and H(pa.tobytes())==r['parentsSHA']and H(tet.tobytes())==r['tetSHA'];assert r['exactAreaConservedAllNondegenerateCutParents']and r['closedEdgeIncidence2']and np.all(tet>=0)
rawX=np.fromfile(rawP/'v59TrapLower-rawAtlas.bin','<f8').reshape(-1,3);rawF=np.fromfile(rawP/'v59TrapLower-faces.bin','<u4').reshape(-1,3);assert H(rawX.tobytes())==M['sourceRawAtlasSHA']and H(rawF.tobytes())==M['sourceRawFacesSHA'] and np.array_equal(rawX[ids],X)
mt=json.load(open(D/(seed+'-exact-material.json')));mo=json.load(open(D/(seed+'-exact-monotone.json')));assert mt['allPassed']and mo['allPassed']and H((D/(seed+'.npz')).read_bytes())==mt['fileSHA']==mo['fileSHA']
shift=[(Q(float(a['origin'][i]))-lo[i])/h for i in range(3)];assert all(v.denominator==1 for v in shift) and all(0<=shift[i] and shift[i]+int(a['sourceShape'][i])<=n[i]for i in range(3))
b=(p/(stem+'-exact.json.gz')).read_bytes();assert H(b)==r['exactCoordinatesGzipSHA'];c=gzip.decompress(b);assert H(c)==r['exactCoordinatesDecodedSHA'];new=json.loads(c);assert len(new)==len(a['source'])-len(X)
def mm(v):
 a,b,c=[Q(float(x))for x in v];return [-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S]
q=[float(v).as_integer_ratio()for v in z['field'].ravel()];den=max(v for _,v in q);I=[tuple(q[3*i+k][0]*(den//q[3*i+k][1])for k in range(3))for i in range(len(z['field']))];src=np.empty((len(a['source']),3),'<f8');Y=np.empty_like(src)
for i in range(len(src)):
 p0=mm(X[i])if i<len(X)else [Q(x)for x in new[i-len(X)]];src[i]=[float(x)for x in p0];u=[(p0[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];w0=[u[k]-cell[k]for k in range(3)];assert all(0<=v<=1 for v in w0)
 order=sorted(range(3),key=lambda k:-w0[k]);a0,b0,c0=[w0[k]for k in order];w=[1-a0,a0-b0,b0-c0,c0];dd=math.lcm(*(v.denominator for v in w));num=[v.numerator*(dd//v.denominator)for v in w];assert sum(num)==dd and min(num)>=0
 nodes=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]];stride=[n[1]*n[2],n[2],1]
 for k in order:nodes.append(nodes[-1]+stride[k])
 ds=dd*den*20000;Y[i]=[111*sum(num[j]*I[nodes[j]][k]for j in range(4))/ds for k in range(3)]
hi=Y.astype('<f4');low=(Y-hi.astype(float)).astype('<f4');dec=hi.astype(float)+low.astype(float);assert np.array_equal(low.astype(float),dec-hi.astype(float))
# Every retained original source vertex is byte-identical to the already
# evaluated exact raw authoritative chart, including all inherited pins.
base=D/(seed+'-part');rr=json.load(open(base/'receipt.json'));assert rr['ownerFloat32Exact']and rr['virtualOwnerFloat32Exact'];rawDec=np.fromfile(base/'lower-decoded.bin','<f8').reshape(-1,3);assert H(rawDec.tobytes())==rr['decodedSHA'];assert np.array_equal(dec[:len(ids)],rawDec[ids])
R=Path('../grid0200/lower-raw-rig');parent=np.fromfile(rawP/'v59TrapLower-parent.bin','<u4');w=np.fromfile(R/'reference/v59TrapLower-weights.bin','<f4');pins=np.flatnonzero(w[parent]==0);assert len(pins)==2055 and np.isin(pins,ids).all()
norm=lambda x:np.linalg.norm(x,axis=-1);A=src[F];B=(dec/float(S))[F];sa=norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=norm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));E0=norm(A-A[:,[1,2,0]]);E1=norm(B-B[:,[1,2,0]]);assert not(sa==0).any()and not(va==0).any()and not(E0==0).any();er=E1/E0;ar=va/sa
rawPa=pa0[pa].astype('<u4');assert len(rawPa)==len(F)
# Audit uses immutable original raw parent identities, not new LOD face IDs.
for name,v in [('hi',hi),('lo',low),('decoded',dec),('source-mm',src),('source-original',rawX),('source-faces',rawF),('faces',F),('parents',rawPa),('lod-parents',pa.astype('<u4'))]:v.tofile(O/f'lower-{name}.bin')
q=dict(scope=__doc__,mode=tag,seed=seed,sourceAtlasSHA=H(rawX.tobytes()),sourceFacesSHA=H(rawF.tobytes()),sourceLodSHA=M['sourceLodSHA'],lodSourceVertices=len(X),lodSourceFaces=len(F0),sourceVertices=len(rawX),sourceFaces=len(rawF),childVertices=len(dec),childFaces=len(F),highSHA=H(hi.tobytes()),lowSHA=H(low.tobytes()),decodedSHA=H(dec.tobytes()),sourceMmSHA=H(src.tobytes()),facesSHA=H(F.tobytes()),parentSHA=H(rawPa.tobytes()),lodParentSHA=H(pa.astype('<u4').tobytes()),rawOwnerFloat32Exact=True,virtualOwnerFloat32Exact=True,ownerFloat32Exact=True,allRetainedSourceVerticesIdenticalToRaw=True,edgeViolations=int(((er<.5)|(er>2)).sum()),areaViolations=int(((ar<.5)|(ar>2)).sum()),edgeRange=[float(er.min()),float(er.max())],areaRange=[float(ar.min()),float(ar.max())],seconds=time.time()-ts,releaseReady=False);(O/'receipt.json').write_text(json.dumps(q,indent=2));print(q,flush=True)
