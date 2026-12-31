"""Exact dyadic source-bound upper trapezius chart evaluation.
Rational original source coordinates / exact split parents; compute
high + residual Float32 actual world buffers. Independent full decoded
triangle edge/area check, no tolerance waiver. Exact pin high bytes
compared to prior measured bone-rigid target."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,gzip,sys,math,time
D=Path('../grid1400');tag=sys.argv[1];z=np.load(D/(tag+'.npz'));h=Q(float(z['step']));lo=tuple(Q(float(x))for x in z['lo']);n=tuple(map(int,z['n']));phase=sys.argv[2];P=D/f'trap-partition-h{float(h):g}-p{phase}';stem='trap-source-partition1400';r=json.load(open(P/(stem+'.json')));a=np.load(P/(stem+'.npz'));H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);src=a['source'];F=a['faces'];pa=a['parent'];tk=a['tet'];assert H(F.tobytes())==r['facesSHA']and H(pa.tobytes())==r['parentsSHA']and H(tk.tobytes())==r['tetSHA'];assert r['exactAreaConservedAllNondegenerateCutParents']and r['closedEdgeIncidence2'];m=json.load(open(D/'trap/trap-compare-manifest.json'));n0=m['vertices'];X0=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);assert np.array_equal(X0,src[:n0])and H(X0.tobytes())==m['sourceRestSHA']==r['sourceSHA'];b=(P/(stem+'-exact.json.gz')).read_bytes();assert H(b)==r['exactCoordinatesGzipSHA'];raw=gzip.decompress(b);assert H(raw)==r['exactCoordinatesDecodedSHA'];new=json.loads(raw);assert len(new)==len(src)-n0
mt=json.load(open(D/(tag+'-exact-material.json')));mo=json.load(open(D/(tag+'-exact-monotone.json')));assert mt['allPassed']and mo['allPassed']and H((D/(tag+'.npz')).read_bytes())==mt['fileSHA']==mo['fileSHA']
assert np.array_equal(a['origin'],z['lo'])and np.array_equal(a['sourceShape'],z['n'])and float(a['step'])==float(h)
cache=P/'trap-bary1400.json.gz';ts=time.time();weights=[]
if cache.exists():
 c=json.load(gzip.open(cache));assert c['sourceSHA']==r['sourceSHA']and c['exactSHA']==r['exactCoordinatesDecodedSHA']and c['n']==list(n)and c['lo']==[float(v)for v in lo];weights=c['weights'];assert len(weights)==len(src)
else:
 for i in range(len(src)):
  p=[Q(float(x))for x in X0[i]]if i<n0 else [Q(x)for x in new[i-n0]]
  u=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in q)
  order=sorted(range(3),key=lambda k:-q[k]);a0,b0,d0=[q[k]for k in order];w=[1-a0,a0-b0,b0-d0,d0];dd=math.lcm(*(v.denominator for v in w));nums=[v.numerator*(dd//v.denominator)for v in w];assert sum(nums)==dd and min(nums)>=0
  nodes=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]];stride=[n[1]*n[2],n[2],1]
  for k in order:nodes.append(nodes[-1]+stride[k])
  weights.append([*nodes,*nums,dd])
  if i%100000==0:print('source',i,round(time.time()-ts),flush=True)
 c={'sourceSHA':r['sourceSHA'],'exactSHA':r['exactCoordinatesDecodedSHA'],'n':list(n),'lo':[float(v)for v in lo],'weights':weights};cache.write_bytes(gzip.compress(json.dumps(c,separators=(',',':')).encode(),mtime=0))
a=[float(v).as_integer_ratio()for v in z['field'].ravel()];den=max(v for _,v in a);assert all(den%v==0 for _,v in a);I=[tuple(a[3*i+k][0]*(den//a[3*i+k][1])for k in range(3))for i in range(len(z['field']))]
Y=np.empty((len(src),3),'<f8')
for i,rr in enumerate(weights):
 j0,j1,j2,j3,a,b,c,d,dd=rr;A,B,C,D0=I[j0],I[j1],I[j2],I[j3];dd*=den*20000;Y[i]=[111*(a*A[k]+b*B[k]+c*C[k]+d*D0[k])/dd for k in range(3)]
hi=Y.astype('<f4');low=(Y-hi.astype(float)).astype('<f4');dec=hi.astype(float)+low.astype(float);assert np.array_equal(low.astype(float),dec-hi.astype(float));C=np.fromfile(D/'trap/trap-owner.u8','u1');target=np.fromfile(D/'trap-extra/ribcurl-cut-12-4-135.f32','<f4').reshape(-1,3);assert np.array_equal(hi[:n0][C!=0],target[C!=0])
norm=lambda x:np.linalg.norm(x,axis=-1);A=src[F];B=(dec/float(S))[F];sa=norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=norm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));E0=norm(A-A[:,[1,2,0]]);E1=norm(B-B[:,[1,2,0]]);er=np.divide(E1,E0,out=np.ones_like(E1),where=E0>0);ar=np.divide(va,sa,out=np.ones_like(va),where=sa>0)
out=D/(tag+'-part');out.mkdir(exist_ok=True)
for name,v in [('hi',hi),('lo',low),('decoded',dec),('source-mm',src),('faces',F),('parents',pa)]:v.tofile(out/f'trap-{name}.bin')
rc={'scope':__doc__,'mode':tag,'sourceSHA':r['sourceSHA'],'facesSHA':H(F.tobytes()),'parentSHA':H(pa.tobytes()),'highSHA':H(hi.tobytes()),'lowSHA':H(low.tobytes()),'decodedSHA':H(dec.tobytes()),'sourceMmSHA':H(src.tobytes()),'sourceParents':len(np.unique(pa)),'vertices':len(src),'childFaces':len(F),'sourceClosedEdgeIncidence2':True,'ownerFloat32Exact':True,'edgeViolations':int(((er<.5)|(er>2)).sum()),'areaViolations':int(((ar<.5)|(ar>2)).sum()),'sourceRoundedDegenerateEdges':int((E0==0).sum()),'sourceRoundedDegenerateFaces':int((sa==0).sum()),'posedRoundedDegenerateFaces':int((va==0).sum()),'minEdgeRatio':float(er.min()),'maxEdgeRatio':float(er.max()),'minAreaRatio':float(ar.min()),'maxAreaRatio':float(ar.max()),'minSourceEdgeMm':float(E0.min()),'minSourceDoubleAreaMm2':float(sa.min()),'seconds':time.time()-ts,'releaseReady':False};(out/'receipt.json').write_text(json.dumps(rc,indent=2));print(rc,flush=True)
