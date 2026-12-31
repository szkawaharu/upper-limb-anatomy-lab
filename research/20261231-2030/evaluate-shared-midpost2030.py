"""Exact shared 135-degree field for original middle and posterior deltoid. Each independently source-conforming
partition is on the same lattice phase. All material/owner identities and
rounded child edge/area checks are required. No release claim."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,gzip,sys,math,time
from scipy.spatial.transform import Rotation
D=Path('../grid1400');P=Path('../grid1500/deltoid-raw');R=Path('/tmp/stock-component1000');tag=sys.argv[1];angle=135;z=np.load(D/(tag+'.npz'));h=Q(float(z['step']));lo=tuple(Q(float(x))for x in z['lo']);n=tuple(map(int,z['n']));H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);ts=time.time();O=D/(tag+'-parts');O.mkdir(exist_ok=True)
mt=json.load(open(D/(tag+'-exact-material.json')));mo=json.load(open(D/(tag+'-exact-monotone.json')));assert mt['allPassed']and mo['allPassed']and H((D/(tag+'.npz')).read_bytes())==mt['fileSHA']==mo['fileSHA']
sr=json.load(open(R/'receipt.json'));pose=next(a for a in sr['poses']if a['angle']==angle);rig=pose['meta']['bones'];m=json.load(open(D/'trap/trap-compare-manifest.json'));N0=m['vertices']
def tx(k,X):
 if k=='trunk':return X.copy()
 r=rig[k];return Rotation.from_quat(r['q']).apply(X-np.array(r['rest'])/float(S))+np.array(r['p'])/float(S)
A=[float(v).as_integer_ratio()for v in z['field'].ravel()];den=max(v for _,v in A);assert all(den%v==0 for _,v in A);I=[tuple(A[3*i+k][0]*(den//A[3*i+k][1])for k in range(3))for i in range(len(z['field']))]
norm=lambda x:np.linalg.norm(x,axis=-1)
records=[]
for part,stem,units,ranges in [
 (D/'shared-midpost-canonical-partition-h12-p000','shared-midpost-canonical-partition2030','atlas',json.load(open(D/'shared-midpost-canonical2030/manifest.json'))['ranges'])]:
 r=json.load(open(part/(stem+'.json')));a=np.load(part/(stem+'.npz'));src=a['source'];F=a['faces'];pa=a['parent'];tk=a['tet'];assert H(F.tobytes())==r['facesSHA']and H(pa.tobytes())==r['parentsSHA']and H(tk.tobytes())==r['tetSHA'];assert r['exactAreaConservedAllNondegenerateCutParents']and r['closedEdgeIncidence2'] ;rawAtlas=np.fromfile(D/'shared-midpost-canonical2030/rawAtlas.f64','<f8').reshape(-1,3) if units=='atlas'else None
 if units=='atlas':assert H(rawAtlas.tobytes())==r['sourceSHA'] and np.array_equal(src[:r['sourceVertices']],np.fromfile(D/'shared-midpost-canonical2030/canonical-world.f64','<f8').reshape(-1,3))
 else:assert H(src[:r['sourceVertices']].tobytes())==r['sourceSHA']
 assert np.all(tk>=0)
 old0=tuple(Q(float(x))for x in a['origin']);shift=[(old0[k]-lo[k])/h for k in range(3)];assert all(x.denominator==1 for x in shift) and float(a['step'])==float(h)
 assert all(0<=shift[k] and shift[k]+int(a['sourceShape'][k])<=n[k] for k in range(3))
 b=(part/(stem+'-exact.json.gz')).read_bytes();assert H(b)==r['exactCoordinatesGzipSHA'];raw=gzip.decompress(b);assert H(raw)==r['exactCoordinatesDecodedSHA'];new=json.loads(raw);assert len(new)==len(src)-r['sourceVertices']
 dec=np.empty((len(src),3),'<f8');srcmm=np.empty_like(dec)
 for i in range(len(src)):
  if i>=r['sourceVertices']:p=[Q(x)for x in new[i-r['sourceVertices']]]
  elif units=='atlas':
   aa,bb,cc=[Q(float(x))for x in rawAtlas[i]];p=[-(aa+14),Q(17,10)/S+cc-1341,bb+72+Q(2,25)/S]
  else:p=[Q(float(x))for x in src[i]]
  srcmm[i]=[float(v)for v in p];u=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in q)
  order=sorted(range(3),key=lambda k:-q[k]);a0,b0,d0=[q[k]for k in order];w=[1-a0,a0-b0,b0-d0,d0];dd=math.lcm(*(v.denominator for v in w));num=[v.numerator*(dd//v.denominator)for v in w];assert sum(num)==dd and min(num)>=0
  nodes=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]];stride=[n[1]*n[2],n[2],1]
  for k in order:nodes.append(nodes[-1]+stride[k])
  ds=dd*den*20000;v=[111*sum(num[j]*I[nodes[j]][k]for j in range(4))/ds for k in range(3)];dec[i]=v
 hi=dec.astype('<f4');low=(dec-hi.astype(float)).astype('<f4');dec=hi.astype(float)+low.astype(float);assert np.array_equal(low.astype(float),dec-hi.astype(float))
 for rg in ranges:
  k=rg['id'];s0,e0=rg['vertexStart'],rg['vertexEnd'];pf0,pf1=rg['faceStart'],rg['faceEnd'];sel=(pa>=pf0)&(pa<pf1);ids=np.union1d(np.arange(s0,e0),np.unique(F[sel]));f=np.searchsorted(ids,F[sel]).astype('<u4');p=(pa[sel]-pf0).astype('<u4');assert np.array_equal(ids[:e0-s0],np.arange(s0,e0))and (ids[e0-s0:]>=r['sourceVertices']).all();X=srcmm[ids];Y=dec[ids];C=np.zeros(e0-s0,np.uint8);orig=src[s0:e0]
  if k=='v59TrapUpper':
   C=np.fromfile(D/'trap/trap-owner.u8','u1');F0=np.fromfile(D/'trap/trap-faces.u32','<u4').reshape(-1,3);W=orig.copy();W[C==2]=tx('clavicle',orig[C==2])
  else:
   st=next(x for x in sr['source']if x['id']==k);b=(R/'reference'/st['files']['weights']['name']).read_bytes();assert H(b)==st['files']['weights']['sha'];w=np.frombuffer(b,'<f4');parent=np.fromfile(P/f'{k}-parent.bin','<u4');C=np.where(w[parent]==0,1,np.where(w[parent]==1,3,0));F0=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);W=srcmm[s0:e0].copy();W[C==1]=tx('scapula',W[C==1]);W[C==3]=tx('humerus',W[C==3])
  exact=np.array_equal(hi[ids[:len(C)]][C!=0],(W[C!=0]*float(S)).astype('<f4'));assert exact,k
  vp=np.fromfile(R/'reference'/st['files']['rest']['name'],'<f4').reshape(-1,3).astype(float)/float(S)
  src2=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src2[src2.index('def weights('):src2.index('def locks(')])
  idx,bw=weights(vp,np.asarray(lo,float),np.asarray(n,int),float(h));mapped=np.einsum('ij,ijk->ik',bw,z['field'][idx])
  virtualExact=all(np.array_equal((mapped[w==ow]*float(S)).astype('<f4'),(tx(bone,vp[w==ow])*float(S)).astype('<f4'))for ow,bone in [(0,'scapula'),(1,'humerus')]);assert virtualExact,k

  A=X[f];B=(Y/float(S))[f];sa=norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=norm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));E0=norm(A-A[:,[1,2,0]]);E1=norm(B-B[:,[1,2,0]]);er=E1/E0;ar=va/sa;assert len(p)==len(f)and np.array_equal(np.unique(p),np.arange(len(F0)))and not (E0==0).any()and not(sa==0).any();assert not(va==0).any()
  a0=int(((er<.5)|(er>2)).sum());a1=int(((ar<.5)|(ar>2)).sum());original=rawAtlas[s0:e0] if units=='atlas' else orig;rec={'id':k,'sourceWorldOrMmSHA':H(original.tobytes()),'sourceUnits':units,'sourceFacesSHA':H(F0.tobytes()),'sourceRawVertices':len(C),'sourceRawFaces':len(F0),'childVertices':len(ids),'childFaces':len(f),'sourceOwnerPins':int((C!=0).sum()),'ownerFloat32Exact':exact,'virtualOwnerFloat32Exact':virtualExact,'virtualOwnerPins':int(((w==0)|(w==1)).sum()),'edgeViolations':a0,'areaViolations':a1,'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'decodedSHA':H(Y.tobytes()),'highSHA':H(hi[ids].tobytes()),'lowSHA':H(low[ids].tobytes()),'facesSHA':H(f.tobytes()),'parentSHA':H(p.tobytes()),'sourceMmSHA':H(X.tobytes()),'releaseReady':False};records.append(rec)
  for label,A in [('source-mm',X),('source-original',original),('source-faces',F0),('decoded',Y),('hi',hi[ids]),('lo',low[ids]),('faces',f),('parents',p),('owner',C)]:A.tofile(O/f'{k}-{label}.bin')
  print(k,rec['childFaces'],a0,a1,exact,flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'fieldSHA':H(z['field'].tobytes()),'angle':angle,'rows':records,'allShapeAndOwnersPassed':all(not x['edgeViolations']and not x['areaViolations']and x['ownerFloat32Exact']for x in records),'seconds':time.time()-ts,'releaseReady':False},indent=2))
