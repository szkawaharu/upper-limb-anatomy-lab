"""Audit whether new triangle-pair intersections arose from replacing a
piecewise-affine ambient map by the unsplit original triangle chord.
Clip affected original source triangles through the exact grid tetrahedra
and test every mapped subtriangle pair; no mesh or product change."""
from pathlib import Path
import numpy as np,sys,json,hashlib,itertools
from fractions import Fraction as Q
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1)
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'))
P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
F=read('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];q=np.load('../results/serratus-native-repaired-870700.npz');G=q['faces'].astype(int);B=q['positionsF32'];nlat=len(L);orig=np.r_[L,B];prior=np.load(D/'localarap-risk-revert-40800.npz');base=orig.copy();base[prior['index']]=prior['position'];cur=base.astype(float)/S;ff=np.r_[F,G+nlat];labs=np.r_[labels,np.full(len(B),10)];parts={str(k):ff[(labs[ff]==k).all(1)] for k in [0,7,8,9,10]}
tag=sys.argv[1] if len(sys.argv)>1 else 'ambient-6-0.2-strict0830';cand=O/(tag+'.npz');q=np.load(cand);v=orig.copy();v[q['index']]=q['position'];grid=np.load(O/(tag.removesuffix('0830')+'-grid0830.npz'));org=grid['origin'];sh=grid['gridShape'];h=float(grid['spacing']);z=grid['displacement'].reshape((*sh,3));fixedGrid=grid['fixed'].reshape(sh);assert not z[fixedGrid.astype(bool)].any();perms=list(itertools.permutations(range(3)));step=np.eye(3,dtype=int);margin=1e-11
def simplex(v):
 g=(v-org)/h;lo=np.floor(g).astype(int);fr=g-lo
 if (lo<0).any() or (lo+1>=sh).any():return np.zeros(3)
 order=np.argsort(-fr);f=fr[order];w=np.r_[1-f[0],f[0]-f[1],f[1]-f[2],f[2]];idx=np.r_[lo[None,:],lo[None,:]+np.cumsum(step[order],0)];return w@z[tuple(idx.T)]
# Verified replay of original F32 outputs across every native vertex.
pos=np.array([p+simplex(p)for p in cur]);f32=(pos*S).astype('<f4');print('replay mismatches',int((f32!=v).any(1).sum()),'max',float(N(f32.astype(float)-v).max()/S),flush=True)
# Per vertex Float64 round-trip may differ at exact lattice tolerance;
# require replay exact or only harmless 1-ulp for numerical investigation.
assert np.max(np.abs(f32.astype(float)-v))<2e-7
def clip(poly,a,c):
 if len(poly)<3:return []
 out=[]
 for p,q in zip(poly,np.roll(poly,-1,axis=0)):
  ap=float(a@p+c);aq=float(a@q+c)
  inside=ap>=-margin;nextin=aq>=-margin
  if inside:out.append(p)
  if inside!=nextin:
   t=np.clip(ap/(ap-aq),0,1);out.append(p+t*(q-p))
 return out
def tris(face):
 x=cur[face];g=(x-org)/h;lo=np.floor(g.min(0)).astype(int);hi=np.floor(g.max(0)).astype(int);out=[];area0=N(np.cross(x[1]-x[0],x[2]-x[0]))/2;area=0.
 for c0 in itertools.product(*(range(lo[i],hi[i]+1)for i in range(3))):
  c0=np.array(c0);g0=g-c0
  for order in perms:
   # Work in barycentric coordinates: linear inequalities in normalized cell.
   poly=list(np.eye(3))
   for axis in range(3):
    poly=clip(poly,g0[:,axis],0);poly=clip(poly,-g0[:,axis],1)
    if len(poly)<3:break
   if len(poly)<3:continue
   poly=clip(poly,g0[:,order[0]]-g0[:,order[1]],0);poly=clip(poly,g0[:,order[1]]-g0[:,order[2]],0)
   if len(poly)<3:continue
   b=np.asarray(poly);p=b@x
   if ((c0<0)|(c0+1>=sh)).any():mapped=p
   else:
    ids=np.r_[c0[None,:],c0[None,:]+np.cumsum(step[list(order)],0)];f=(b@g0)[:,order];w=np.c_[1-f[:,0],f[:,0]-f[:,1],f[:,1]-f[:,2],f[:,2]];mapped=p+w@z[tuple(ids.T)]
   for i in range(1,len(p)-1):
    a=np.array([0,i,i+1]);ar=N(np.cross(p[i]-p[0],p[i+1]-p[0]))/2
    if ar<max(area0*1e-12,1e-15):continue
    area+=ar;out.append((mapped[a]*S,b[a]))
 if abs(area-area0)>max(area0*1e-7,1e-10):return out,False,area/area0
 return out,True,area/area0
def compare(a,b):
 pa,ca,aa=tris(a);pb,cb,ab=tris(b);r0,_=classify(base[a],base[b]);r1,_=classify(v[a],v[b]);assert r1!='separated'
 exact=[];f32hits=[]
 for i,(t,ba) in enumerate(pa):
  for j,(u,bb) in enumerate(pb):
   if ((t.min(0)>u.max(0))|(u.min(0)>t.max(0))).any():continue
   ty,_=classify(t,u)
   if ty!='separated':exact.append([i,j,ty])
   ty,_=classify(t.astype('<f4'),u.astype('<f4'))
   if ty!='separated':f32hits.append([i,j,ty])
 return {'before':r0,'chord':r1,'firstPieces':len(pa),'secondPieces':len(pb),'coverageOK':ca and cb,'originalAreaRatio':[aa,ab],'exactPieceHits':exact,'float32PieceHits':f32hits}
j=json.load(open(O/'ambient-6-contact-proof0830.json'))['rows'][0];assert j['file']==tag+'.npz';pairs=[]
for i,k in j['addedPairs']:pairs.append(('lat-serr',int(i),int(k),F[i],G[k]+nlat))
# Include all new nonadjacent self and internal-sheet pairs. Shared-feature
# pairs are known adjacent, requiring different exact topology semantics.
j=json.load(open(O/(tag+'-self-sheet0730.json')))
for row in j['rows']:
 if 'part'in row:
  k=row['part'];fs=parts[k]
  for i,l in row['nonadjacent']['addedPairs']:pairs.append(('self-'+k,i,l,fs[i],fs[l]))
 else:
  a,b=row['pair']
  for i,l in row['addedPairs']:pairs.append(('internal-'+a+'-'+b,i,l,parts[a][i],parts[b][l]))
out=[]
for k,i,j,a,b in pairs:
 row={'source':k,'pair':[i,j],**compare(a,b)};out.append(row);print(json.dumps(row),flush=True)
res={'scope':__doc__,'candidateSHA':H(cand.read_bytes()),'rows':out,'totalNewChordPairs':len(out),'subdivision64Resolved':sum(not r['exactPieceHits'] and r['coverageOK']for r in out),'subdivision32Resolved':sum(not r['float32PieceHits'] and r['coverageOK']for r in out),'releaseReady':False}
(O/'ambient-subdivision0830.json').write_text(json.dumps(res,indent=2));print('summary', {k:v for k,v in res.items()if k!='rows'},flush=True)
