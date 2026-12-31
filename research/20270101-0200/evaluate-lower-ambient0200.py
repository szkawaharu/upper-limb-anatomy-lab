"""Lower trapezius exact canonical source partition/decode under
independent measured raw lower field. Preserve original inherited source
trunk pin identities and shape; no new attachment or release."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,gzip,sys,math,time
from scipy.spatial.transform import Rotation
D=Path('../grid1400');P=Path('../grid0200/lower-canonical0200');R=Path('/tmp/stock-component1000');N0=Path('../grid0200/lower-raw');tag=sys.argv[1];z=np.load(D/(tag+'.npz'));h=Q(float(z['step']));lo=tuple(Q(float(x))for x in z['lo']);n=tuple(map(int,z['n']));H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);ts=time.time();O=D/(tag+'-part');O.mkdir(exist_ok=True);part=Path(f'../grid0200/lower-canonical-partition-h{float(h):g}-p000');stem='lower-canonical-partition0200';k='v59TrapLower'
r=json.load(open(part/(stem+'.json')));a=np.load(part/(stem+'.npz'));X=np.fromfile(P/'rawAtlas.f64','<f8').reshape(-1,3);F=a['faces'];pa=a['parent'];tk=a['tet'];assert H(X.tobytes())==r['sourceSHA']and H(F.tobytes())==r['facesSHA']and H(pa.tobytes())==r['parentsSHA']and H(tk.tobytes())==r['tetSHA'];assert r['exactAreaConservedAllNondegenerateCutParents']and r['closedEdgeIncidence2']and np.all(tk>=0)
mt=json.load(open(D/(tag+'-exact-material.json')));mo=json.load(open(D/(tag+'-exact-monotone.json')));assert mt['allPassed']and mo['allPassed']and H((D/(tag+'.npz')).read_bytes())==mt['fileSHA']==mo['fileSHA']
old0=tuple(Q(float(x))for x in a['origin']);shift=[(old0[i]-lo[i])/h for i in range(3)];assert all(x.denominator==1 for x in shift) and float(a['step'])==float(h) and all(0<=shift[i]and shift[i]+int(a['sourceShape'][i])<=n[i]for i in range(3))
b=(part/(stem+'-exact.json.gz')).read_bytes();assert H(b)==r['exactCoordinatesGzipSHA'];raw=gzip.decompress(b);assert H(raw)==r['exactCoordinatesDecodedSHA'];new=json.loads(raw);assert len(new)==len(a['source'])-len(X)
def mm(v):
 a,b,c=[Q(float(x))for x in v];return [-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S]
A=[float(v).as_integer_ratio()for v in z['field'].ravel()];den=max(v for _,v in A);assert all(den%v==0 for _,v in A);I=[tuple(A[3*i+k][0]*(den//A[3*i+k][1])for k in range(3))for i in range(len(z['field']))];dec=np.empty((len(a['source']),3),'<f8');src=np.empty_like(dec)
for i in range(len(dec)):
 p=mm(X[i])if i<len(X)else [Q(x)for x in new[i-len(X)]];src[i]=[float(x)for x in p];u=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in q)
 order=sorted(range(3),key=lambda k:-q[k]);a0,b0,d0=[q[k]for k in order];w=[1-a0,a0-b0,b0-d0,d0];dd=math.lcm(*(v.denominator for v in w));num=[v.numerator*(dd//v.denominator)for v in w];assert sum(num)==dd and min(num)>=0
 nodes=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]];stride=[n[1]*n[2],n[2],1]
 for k0 in order:nodes.append(nodes[-1]+stride[k0])
 ds=dd*den*20000;dec[i]=[111*sum(num[j]*I[nodes[j]][k0]for j in range(4))/ds for k0 in range(3)]
hi=dec.astype('<f4');low=(dec-hi.astype(float)).astype('<f4');dec=hi.astype(float)+low.astype(float);assert np.array_equal(low.astype(float),dec-hi.astype(float))
sr=json.load(open(R/'receipt.json'));st=next(x for x in sr['source']if x['id']==k);w=np.fromfile(R/'reference'/st['files']['weights']['name'],'<f4');parent=np.fromfile(N0/f'{k}-parent.bin','<u4');mask=w[parent]==0;assert (w[parent]==1).sum()==0;target=(src[:len(X)][mask]*float(S)).astype('<f4');exact=np.array_equal(hi[:len(X)][mask],target);assert exact
cv=np.fromfile(R/'reference'/st['files']['rest']['name'],'<f4').reshape(-1,3);s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);j,wv=weights(cv[w==0].astype(float)/float(S),z['lo'],z['n'],float(h));vv=(np.einsum('ij,ijk->ik',wv,z['field'][j])*float(S)).astype('<f4');virtExact=np.array_equal(vv,cv[w==0]);assert virtExact
norm=lambda x:np.linalg.norm(x,axis=-1);A=src[F];B=(dec/float(S))[F];sa=norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=norm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));E0=norm(A-A[:,[1,2,0]]);E1=norm(B-B[:,[1,2,0]]);assert not(sa==0).any()and not(va==0).any()and not(E0==0).any();er=E1/E0;ar=va/sa
F0=np.fromfile(N0/f'{k}-faces.bin','<u4').reshape(-1,3);assert H(F0.tobytes())==r['sourceFacesSHA']
for name,v in [('hi',hi),('lo',low),('decoded',dec),('source-mm',src),('source-original',X),('source-faces',F0),('faces',F),('parents',pa)]:v.tofile(O/f'lower-{name}.bin')
q={'scope':__doc__,'mode':tag,'sourceAtlasSHA':H(X.tobytes()),'sourceFacesSHA':H(F0.tobytes()),'sourceVertices':len(X),'sourceFaces':len(F0),'childVertices':len(dec),'childFaces':len(F),'highSHA':H(hi.tobytes()),'lowSHA':H(low.tobytes()),'decodedSHA':H(dec.tobytes()),'sourceMmSHA':H(src.tobytes()),'facesSHA':H(F.tobytes()),'parentSHA':H(pa.tobytes()),'rawTrunkPins':int(mask.sum()),'rawScapulaPins':0,'virtualTrunkPins':int((w==0).sum()),'virtualOwnerFloat32Exact':virtExact,'ownerFloat32Exact':exact,'edgeViolations':int(((er<.5)|(er>2)).sum()),'areaViolations':int(((ar<.5)|(ar>2)).sum()),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'seconds':time.time()-ts,'releaseReady':False}
(O/'receipt.json').write_text(json.dumps(q,indent=2));print(q,flush=True)
