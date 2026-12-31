"""Complete exact source-separated intergroup witness audit for one sampled
component-local candidate, including candidate separating-axis proposals.
Not a complete native/self/adjacent/bone or clinical qualification. Axes
are fixed linear diagnostic proposals for later coupled optimization, not
clearance or permission to move actual attachment points."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,sys,gzip,time
from fractions import Fraction as Q
from functools import lru_cache
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));B=Path('../grid1000');m=sys.argv[1];variant=sys.argv[2];D=B/(f'part90-{m}'if variant=='original'else f'part90-contact-{m}');O=Path('../contact1000');H=lambda b:hashlib.sha256(b).hexdigest()
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');F0=rd('faces').astype(int);labels=np.load('research/20261229-2330/native-lat-source2330.npz')['labels'];grp=np.where(labels==9,0,labels)
q=json.load(open(D/'receipt.json'));V=np.fromfile(D/f'{m}-decoded.bin','<f8').reshape(-1,3);F=np.fromfile(D/f'{m}-faces.bin','<u4').reshape(-1,3);parents=np.fromfile(D/f'{m}-parents.bin','<u4');assert H(V.tobytes())==q['decodedSHA']and H(F.tobytes())==q['facesSHA']and H(parents.tobytes())==q['parentSHA']
src=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(src[src.index('def add('):src.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def e(v):return tuple(Q.from_float(float(x))for x in v)
@lru_cache(None)
def v(i):return e(V[i])
@lru_cache(None)
def x(i):return e(X0[i])
@lru_cache(None)
def parent_type(i,j):return classifyQ([x(int(k))for k in F0[i]],[x(int(k))for k in F0[j]])[0]
part=grp[F0[parents,0]];a=D/f'{m}-self-pairs.u32'
# Reuse broad candidate file only together with its same-pose receipt identity.
r0=json.load(open(D/'necessary-contact.json'));assert r0['positionSHA']==q['decodedSHA']and r0['facesSHA']==q['facesSHA'];pairs=np.fromfile(a,'<u4').reshape(-1,2);meta=r0['rows'][0]['broad'];assert len(pairs)==meta['exactCandidates'];p0=pairs[part[pairs[:,0]]!=part[pairs[:,1]]]
def axes(A,B):
 e0=A[[1,2,0]]-A;e1=B[[1,2,0]]-B
 ax=np.asarray([np.cross(e0[0],e0[1]),np.cross(e1[0],e1[1])]+[np.cross(u,v)for u in e0 for v in e1]);norm=np.linalg.norm(ax,axis=1);ax=ax[norm>1e-12]/norm[norm>1e-12,None]
 if not len(ax):return None
 a=A@ax.T;b=B@ax.T;g1=a.max(0)-b.min(0);g2=b.max(0)-a.min(0);k=int(np.argmin(np.r_[g1,g2]));n=ax[k] if k<len(ax)else -ax[k-len(ax)];gap=float(np.r_[g1,g2][k]);return n.tolist(),max(gap,0)/.00555
from collections import Counter,defaultdict
w={};ct=Counter();group=Counter();old=0;unresolved=0;t0=time.time()
for k,(i,j)in enumerate(p0):
 i,j=int(i),int(j);a0,b0=int(parents[i]),int(parents[j]);t,_=classifyQ([v(int(k0))for k0 in F[i]],[v(int(k0))for k0 in F[j]]);ct[t]+=1
 if t=='separated':continue
 if t=='degenerate':unresolved+=1;continue
 key=tuple(sorted((a0,b0)));s=parent_type(*key)
 if s=='degenerate':unresolved+=1;continue
 if s!='separated':old+=1;continue
 g0=tuple(sorted((int(part[i]),int(part[j]))));group[g0]+=1
 ax=axes(V[F[i]],V[F[j]])
 rec={'child':[i,j],'childVertices':[F[i].tolist(),F[j].tolist()],'parents':[a0,b0],'groups':[int(part[i]),int(part[j])],'actualType':t,'separatingAxis':None if ax is None else ax[0],'minimumSATPushMm':None if ax is None else ax[1]}
 if key not in w:w[key]=rec
 else:
  # Largest required projection push among observed child intersections for a
  # source parent pair is a useful representative, not complete clearance.
  if (rec['minimumSATPushMm'] or 0)>(w[key]['minimumSATPushMm'] or 0):w[key]=rec
 if k%2000==0:print(m,variant,k,'/',len(p0),'distinct new parent',len(w),flush=True)
out={'scope':__doc__,'mode':m,'variant':variant,'positionSHA':q['decodedSHA'],'facesSHA':q['facesSHA'],'broadIntergroupCandidates':len(p0),'actualClassifications':dict(ct),'newSourceSeparatedParentPairs':len(w),'newSourceSeparatedChildPairs':sum(group.values()),'sourceContactingParentChildPairs':old,'unresolved':unresolved,'newChildGroupCounts':[{'groups':list(k),'count':v}for k,v in sorted(group.items())],'witnesses':list(w.values()),'seconds':time.time()-t0,'releaseReady':False}
(D/'intergroup-witness.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0));print({k:v for k,v in out.items() if k!='witnesses'},flush=True)
