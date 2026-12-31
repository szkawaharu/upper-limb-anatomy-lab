"""Independently rebuild exact raw/LOD rational field display buffers.
Compare all buffer/source/hash identities to previously audited local
candidates. Does not claim full anatomical/dynamic/release acceptance."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,hashlib,math,sys
R=Path('research/20270101-0330');R1=Path('research/20270101-0300');R0=Path('research/20270101-0200');G=Path('../grid0300');D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);P0=Path('../grid0200/lower-canonical0200')
def mm(v):
 a,b,c=[Q(float(x))for x in v];return [-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S]
for angle,mode in [(a,m)for a in [30,60,90,171]for m in ['raw','lod']]:
 seed=f'lower-scapula-gap-a{angle}-0300' if angle in [30,60] else 'lower-smooth-ambient-a90-h16-rank00200' if angle==90 else 'lower-scapula-gap-a0200'
 if mode=='raw':
  tag=seed;P=P0;p=Path('../grid0200/lower-canonical-partition-h16-p000');stem='lower-canonical-partition0200';Rr=R0 if angle==171 else R1
 else:
  tag=f'lower-lod-residual-a{angle}-0330';P=G/'lower-lod-residual-canonical0300';p=G/'lower-lod-residual-canonical-partition-h16-p000';stem='lower-lod-residual-canonical-partition0300';Rr=R
 z=np.load(D/(seed+'.npz'))
 mt=json.load(open(D/(seed+'-exact-material.json')));mo=json.load(open(D/(seed+'-exact-monotone.json')));assert mt['allPassed']and mo['allPassed']and H((D/(seed+'.npz')).read_bytes())==mt['fileSHA']==mo['fileSHA']
 h=Q(float(z['step']));lo=tuple(Q(float(x))for x in z['lo']);n=tuple(map(int,z['n']));rr=[float(v).as_integer_ratio()for v in z['field'].ravel()];den=max(v for _,v in rr);I=[tuple(rr[3*i+k][0]*(den//rr[3*i+k][1])for k in range(3))for i in range(len(z['field']))]
 q=json.load(open(Rr/(tag+'-part-receipt.json')));M=json.load(open(P/'manifest.json'));u=json.load(open(p/(stem+'.json')));a=np.load(p/(stem+'.npz'));X=np.fromfile(P/'rawAtlas.f64','<f8').reshape(-1,3);F=a['faces'];pa=a['parent'];assert H(X.tobytes())==u['sourceSHA']and H(F.tobytes())==u['facesSHA']==q['facesSHA']and H(pa.tobytes())==u['parentsSHA'];assert u['exactAreaConservedAllNondegenerateCutParents']and u['closedEdgeIncidence2']
 shift=[(Q(float(a['origin'][i]))-lo[i])/h for i in range(3)];assert all(v.denominator==1 for v in shift)and all(0<=shift[i] and shift[i]+int(a['sourceShape'][i])<=n[i]for i in range(3))
 if mode=='raw':assert H(pa.tobytes())==q['parentSHA']
 else:
  zz=np.load(G/'lower-lod-residual0330.npz');pa0=zz['retainedFaceIds'];assert H(pa0[pa].astype('<u4').tobytes())==q['parentSHA']
 b=(p/(stem+'-exact.json.gz')).read_bytes();assert H(b)==u['exactCoordinatesGzipSHA'];c=gzip.decompress(b);assert H(c)==u['exactCoordinatesDecodedSHA'];new=json.loads(c);assert len(new)==len(a['source'])-len(X)
 src=np.empty((len(a['source']),3),'<f8');Y=np.empty_like(src)
 for i in range(len(src)):
  p0=mm(X[i])if i<len(X)else [Q(x)for x in new[i-len(X)]];src[i]=[float(x)for x in p0];u0=[(p0[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u0[k]//1)for k in range(3)];w0=[u0[k]-cell[k]for k in range(3)];assert all(0<=v<=1 for v in w0)
  order=sorted(range(3),key=lambda k:-w0[k]);a0,b0,c0=[w0[k]for k in order];w=[1-a0,a0-b0,b0-c0,c0];dd=math.lcm(*(v.denominator for v in w));num=[v.numerator*(dd//v.denominator)for v in w];assert sum(num)==dd and min(num)>=0
  nodes=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]];stride=[n[1]*n[2],n[2],1]
  for k in order:nodes.append(nodes[-1]+stride[k])
  ds=dd*den*20000;Y[i]=[111*sum(num[j]*I[nodes[j]][k]for j in range(4))/ds for k in range(3)]
 hi=Y.astype('<f4');low=(Y-hi.astype(float)).astype('<f4');dec=hi.astype(float)+low.astype(float);assert np.array_equal(low.astype(float),dec-hi.astype(float))
 assert H(hi.tobytes())==q['highSHA']and H(low.tobytes())==q['lowSHA']and H(dec.tobytes())==q['decodedSHA']and H(src.tobytes())==q['sourceMmSHA']
 O=D/(tag+'-part');O.mkdir(exist_ok=True);assert len(dec)==q['childVertices']and len(F)==q['childFaces'];(O/'receipt.json').write_text(json.dumps(q,indent=2))
 for name,a0 in [('hi',hi),('lo',low),('faces',F)]:a0.tofile(O/f'lower-{name}.bin')
 print('Independent exact reconstructed',tag,q['childFaces'],q['decodedSHA'],flush=True)
