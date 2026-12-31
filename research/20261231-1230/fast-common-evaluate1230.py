"""Reusable exact source-barycentric integer mapping for immutable H12
common partition, separately checked against the slow independent rational
evaluator. Source geometry, original parents, exact child tetra coverage
and field masks must match the prior verified source proof. New field
material/monotone, true pin/seam encoding, actual split shape independently
checked. Contact and device acceptance remain separate."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,time,math
from fractions import Fraction as Q
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));W=Path('../grid1200');B=W/'partition-h12-p000';O=Path('../grid1230');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');F0=rd('faces');n0=len(X0)
meta=json.load(open(B/'common-source-partition1200.json'));p=np.load(B/'common-source-partition1200.npz');F=p['faces'];pa=p['parent'];tk=p['tet'];assert H(F.tobytes())==meta['facesSHA'] and H(pa.tobytes())==meta['parentsSHA'] and H(tk.tobytes())==meta['tetSHA']
refPath=W/'commonrefine-fixed-h12-p000-w2.5-part/receipt.json';ref=json.load(open(refPath if refPath.exists()else Path('research/20261231-1200/commonrefine-fixed-h12-p000-w2.5-part-receipt.json')));assert ref['sourceSHA']==meta['sourceSHA'] and ref['facesSHA']==meta['facesSHA'] and ref['parentSHA']==meta['parentsSHA'] and ref['exactSourceChildTetraCoverage'] and ref['sourceClosedEdgeIncidence2'] and ref['allMaterialChildCellsCovered']
seed=np.load(W/'commonrefine-fixed-h12-p000-w2.5.npz');lo=tuple(Q(float(v))for v in seed['lo']);n=tuple(map(int,seed['n']));h=Q(float(seed['step']));cache=O/'common-h12-integer-bary1230.json.gz';xp=O/'common-h12-source-mm1230.f64';cp=O/'common-h12-integer-receipt1230.json'
if sys.argv[1]=='cache':
 t=time.time();b=(B/'common-source-partition1200-exact.json.gz').read_bytes();assert H(b)==meta['exactCoordinatesGzipSHA'] and H(gzip.decompress(b))==meta['exactCoordinatesDecodedSHA'];new=json.loads(gzip.decompress(b));assert len(new)+n0==len(p['source']) and np.array_equal(p['source'][:n0],X0)
 X=np.empty((len(p['source']),3),'<f8');w0=[]
 for i in range(len(X)):
  v=[Q(float(x))/S for x in X0[i]]if i<n0 else [Q(x)for x in new[i-n0]];X[i]=[float(x)for x in v]
  u=[(v[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in q)
  order=sorted(range(3),key=lambda k:-q[k]);a,b,d=[q[k]for k in order];w=[1-a,a-b,b-d,d];dd=math.lcm(*(v.denominator for v in w));nums=[v.numerator*(dd//v.denominator)for v in w];assert sum(nums)==dd and min(nums)>=0
  nodes=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]];stride=[n[1]*n[2],n[2],1]
  for k in order:nodes.append(nodes[-1]+stride[k])
  w0.append([*nodes,*nums,dd])
  if i%100000==0:print('source cached',i,round(time.time()-t,1),flush=True)
 assert H(X.tobytes())==ref['sourceMmSHA'];xp.write_bytes(X.tobytes());raw=json.dumps(w0,separators=(',',':')).encode();cache.write_bytes(gzip.compress(raw,mtime=0));meta0={'scope':__doc__,'cacheSHA':H(cache.read_bytes()),'rawSHA':H(raw),'sourceMmSHA':ref['sourceMmSHA'],'sourcePartitionSHA':meta['sourceSHA'],'facesSHA':ref['facesSHA'],'parentSHA':ref['parentSHA'],'tetSHA':meta['tetSHA'],'exactCoordinatesDecodedSHA':meta['exactCoordinatesDecodedSHA'],'materialMaskSHA':H(seed['retained'].tobytes()),'boundaryMaskSHA':H(seed['boundary'].tobytes()),'n':n,'lo':[float(v)for v in lo],'stepMm':float(h),'vertices':len(w0),'seconds':time.time()-t};cp.write_text(json.dumps(meta0,indent=2));print(meta0,flush=True);exit()
mode,label=sys.argv[1:3];t=time.time();q0=json.load(open(cp));b=cache.read_bytes();assert H(b)==q0['cacheSHA'];raw=gzip.decompress(b);assert H(raw)==q0['rawSHA'];weights=json.loads(raw);X=np.fromfile(xp,'<f8').reshape(-1,3);assert H(X.tobytes())==q0['sourceMmSHA']==ref['sourceMmSHA'] and len(X)==len(weights)==q0['vertices'];assert meta['sourceSHA']==q0['sourcePartitionSHA'] and meta['tetSHA']==q0['tetSHA'] and meta['exactCoordinatesDecodedSHA']==q0['exactCoordinatesDecodedSHA']
file=W/(label+'.npz');z=np.load(file);mt=json.load(open(W/(label+'-exact-material.json')));mo=json.load(open(W/(label+'-exact-monotone.json')));q=json.load(open(W/(label+'.json')));assert H(file.read_bytes())==mt['fileSHA']==mo['fileSHA']==q['fileSHA'] and mt['allPassed'] and mo['allPassed'] and H(z['field'].tobytes())==mt['fieldSHA']==mo['fieldSHA']==q['fieldSHA']
assert np.array_equal(z['lo'],seed['lo']) and np.array_equal(z['n'],seed['n']) and z['step']==seed['step'] and H(z['retained'].tobytes())==q0['materialMaskSHA'] and H(z['boundary'].tobytes())==q0['boundaryMaskSHA']
if mode=='slide':assert q['guardedProximityPass']
# Verify every child assigned cell remains in same exact source proof and
# candidate field's material and boundary masks. Immutable split topology.
global0=np.asarray(p['origin']);cells=tk[:,:3]+np.rint((global0-z['lo'])/float(h)).astype(int);assert (cells>=0).all()and(cells<z['n']-1).all();assert z['retained'][tuple(cells.T)].all() and z['boundary'][tuple(cells.T)].all()
a=[float(v).as_integer_ratio()for v in z['field'].ravel()];den=max(v for _,v in a);assert all(den%v==0 for _,v in a);I=[tuple(a[3*i+j][0]*(den//a[3*i+j][1])for j in range(3))for i in range(len(z['field']))]
Y=np.empty_like(X)
for i,r in enumerate(weights):
 j0,j1,j2,j3,a,b,c,d,dd=r;A,B1,C,D=I[j0],I[j1],I[j2],I[j3];dd*=den*20000;Y[i]=[111*(a*A[k]+b*B1[k]+c*C[k]+d*D[k])/dd for k in range(3)]
hi=Y.astype('<f4');low=(Y-hi.astype(float)).astype('<f4');dec=hi.astype(float)+low.astype(float);assert np.array_equal(low.astype(float),dec-hi.astype(float))
ids=rd('sourceIndex')[rd('pins')];owners=rd('owners');sel=(owners!=1)if mode=='slide'else np.ones(len(ids),bool);orig=z['position'].astype('<f4');assert H(orig.tobytes())==q['positionSHA'] and np.array_equal(hi[ids[sel]],orig[ids[sel]])
_,iv=np.unique(X0,axis=0,return_inverse=True);_,first=np.unique(iv,return_index=True);assert np.array_equal(dec[:n0],dec[first][iv])
N=lambda a:np.linalg.norm(a,axis=-1);A=X[F];B1=(dec/float(S))[F];sa=N(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=N(np.cross(B1[:,1]-B1[:,0],B1[:,2]-B1[:,0]));E0=N(A-A[:,[1,2,0]]);E1=N(B1-B1[:,[1,2,0]]);er=np.divide(E1,E0,out=np.ones_like(E1),where=E0>0);ar=np.divide(va,sa,out=np.ones_like(va),where=sa>0);bad=(er<.5)|(er>2);badA=(ar<.5)|(ar>2)
rows=[{'group':0,'childFaces':len(F),'sourceRoundedDegenerate':int((sa==0).sum()),'posedRoundedDegenerate':int((va==0).sum()),'edgeViolations':int(bad.sum()),'areaViolations':int(badA.sum()),'minEdgeRatio':float(er.min()),'maxEdgeRatio':float(er.max()),'minAreaRatio':float(ar.min()),'maxAreaRatio':float(ar.max())}]
target=W/(label+'-part');target.mkdir(exist_ok=True)
rc={'scope':__doc__,'mode':mode,'sourceSHA':meta['sourceSHA'],'facesSHA':H(F.tobytes()),'parentSHA':H(pa.tobytes()),'highSHA':H(hi.tobytes()),'lowSHA':H(low.tobytes()),'decodedSHA':H(dec.tobytes()),'sourceMmSHA':H(X.tobytes()),'sourceParents':len(np.unique(pa)),'vertices':len(X),'childFaces':len(F),'sourceClosedEdgeIncidence2':True,'ownerFloat32Exact':True,'allSourceSeamsDecodedExact':True,'nearBoundaryExactChecks':ref['nearBoundaryExactChecks'],'exactSourceChildTetraCoverage':True,'sourceCoverageProofReusedByExactHash':True,'allMaterialChildCellsCovered':True,'rows':rows,'edgeViolations':int(bad.sum()),'areaViolations':int(badA.sum()),'seconds':time.time()-t,'releaseReady':False}
if (target/'receipt.json').exists():
 old=json.load(open(target/'receipt.json'))
 for k in ['sourceSHA','facesSHA','parentSHA','highSHA','lowSHA','decodedSHA','sourceMmSHA','sourceParents','vertices','childFaces','rows','edgeViolations','areaViolations']:assert old[k]==rc[k],(k,old[k],rc[k])
 (O/(label+'-fast-eval-equivalence.json')).write_text(json.dumps(rc,indent=2));print('BIT EXACT MATCH independent slow evaluator',label,rc['seconds'],flush=True)
else:
 for name,v in [('hi',hi),('lo',low),('decoded',dec),('source-mm',X),('faces',F),('parents',pa)]:v.tofile(target/f'{mode}-{name}.bin')
 (target/'receipt.json').write_text(json.dumps(rc,indent=2));print('EXACT NEW',label,rc['edgeViolations'],rc['areaViolations'],rc['seconds'],flush=True)
