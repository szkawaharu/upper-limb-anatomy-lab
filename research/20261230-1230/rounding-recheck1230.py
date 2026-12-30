"""Independent localized contact and shape recheck of Float32 encoding
changes. Complete actual-candidate AABB+projection scan, exact predicate
for every possible pair involving a changed triangle, plus direct old
witness retest. Unchanged pairs retain previous exact audit; no release."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,subprocess,importlib.util
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
D=Path('../../work1230/results');B=Path(sys.argv[2]);P=Path('/tmp/native-lat-field0200');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
mode=sys.argv[1];candidate=Path(sys.argv[3]);oldwitness=Path(sys.argv[4]);tag=sys.argv[5];c=np.load(B/'compact-common-partition1200.npz');F=c['faces'];parent=c['parent'];used=c['used'];rec=json.load(open(B/'common-source-partition1200.json'));n=rec['sourceVertices']
V0=np.fromfile(B/f'compact-common-{mode}1200.f32','<f4').reshape(-1,3);V=np.fromfile(candidate,'<f4').reshape(-1,3);assert V.shape==V0.shape
M=json.load(open(P/'manifest.json'))
def rd(k):
 a=M['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X0=rd('sourceFloat32');F0=rd('faces');pins=rd('sourceIndex')[rd('pins')];assert np.array_equal(V[pins],V0[pins]);raw=(B/'common-source-partition1200-exact.json.gz').read_bytes();assert H(raw)==rec['exactCoordinatesGzipSHA'];new=json.loads(gzip.decompress(raw))
s=(Path('research')/'pec_three_exact_contact1230.py').read_text();s=s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U');exec(compile(s,'exact rational helper','exec'))
@lru_cache(None)
def orig(i):return tuple(Q.from_float(float(x))for x in X0[i])
@lru_cache(None)
def source(i):
 j=int(used[i]);return orig(j)if j<n else tuple(Q(x)*S for x in new[j-n])
@lru_cache(None)
def actual(i):return tuple(Q.from_float(float(x))for x in V[i])
@lru_cache(None)
def origpair(i,j):return classifyQ([orig(int(k))for k in F0[i]],[orig(int(k))for k in F0[j]])[0]
changed=np.any(V!=V0,axis=1);active=changed[F].any(1);print('changed verts',int(changed.sum()),'faces',int(active.sum()),flush=True)
f=D/(tag+'-faces.u32');F.tofile(f);bp=D/(tag+'-possible.u32');r=json.loads(subprocess.check_output([str(D/'strict-triangle-broad1230'),str(candidate),str(f),'self',str(bp)],text=True));p=np.fromfile(bp,'<u4').reshape(-1,2);assert len(p)==r['exactCandidates'];p=p[active[p].any(1)]
# Original witness pairs that did not touch any changed face retain
# their result; directly test all of them anyway.
old=json.loads(gzip.decompress(oldwitness.read_bytes()));prev=np.array([x['child']for x in old['newOrIncreased']if x['sourceChild']=='separated'],dtype='<u4').reshape(-1,2);p=np.unique(np.concatenate([p,prev]),axis=0)
dim={'separated':-1,'point':0,'segment':1,'area':2};newhits=[];unc=[];counts=Counter();newparents=set()
for i,j in p:
 i,j=int(i),int(j);a,b=int(parent[i]),int(parent[j]);ty,y=classifyQ([actual(int(k))for k in F[i]],[actual(int(k))for k in F[j]]);counts[ty]+=1
 if ty=='separated':continue
 if ty=='degenerate':unc.append([i,j]);continue
 st,_=classifyQ([source(int(k))for k in F[i]],[source(int(k))for k in F[j]]);pt=origpair(*sorted((a,b)))
 if st=='degenerate':unc.append([i,j]);continue
 if st=='separated' or dim[ty]>dim[st]:
  newhits.append({'child':[i,j],'parent':[a,b],'sourceChild':st,'sourceParent':pt,'actual':ty,'actualMeasureMmOrMm2':float(y)**.5/float(S)**(2 if ty=='area'else 1)})
 if pt=='separated':newparents.add(tuple(sorted((a,b))))
# Exact shared pair check for changed faces.
sp=importlib.util.spec_from_file_location('shared',Path('../../work1100/results/exact-shared-feature1100.py'));sh=importlib.util.module_from_spec(sp);sp.loader.exec_module(sh);ps=sh.pair_list(F,active);z=sh.audit(V,F,ps)
class Src:
 def __getitem__(self,i):return source(int(i))
q=Src();sharedNew=[];sharedUnc=[]
for w in z['witnesses']:
 i,j=w['pair'];a,b=tuple(map(int,F[i])),tuple(map(int,F[j]));aa=[source(k)for k in a];bb=[source(k)for k in b];nn=sh.cross(sh.sub(aa[1],aa[0]),sh.sub(aa[2],aa[0]));mm=sh.cross(sh.sub(bb[1],bb[0]),sh.sub(bb[2],bb[0]));st=sh.relation(q,a,b,nn,mm)
 if w['kind']in ('degenerate','invalid-cut')or st in ('degenerate','invalid-cut'):sharedUnc.append(w)
 elif st.startswith('ok'):sharedNew.append(w)
# Actual shape of the affected triangles, same established bands.
N=lambda x:np.linalg.norm(x,axis=-1);X=np.load(B/f'conforming-common-{mode}1200-diagnostic.npz')['source64'][used];a=X[F[active]];b=V.astype(float)[F[active]]/float(S);ed=N(a-a[:,[1,2,0]]);er=N(b-b[:,[1,2,0]])/ed;v=a[:,1]-a[:,0];l=N(v);u=v/l[:,None];w=a[:,2]-a[:,0];d=(w*u).sum(1);h=N(np.cross(v,w))/l;A=N(np.cross(b[:,1]-b[:,0],b[:,2]-b[:,0]))/(l*h);J=np.stack([(b[:,1]-b[:,0])/l[:,None],(b[:,2]-b[:,0]-d[:,None]*(b[:,1]-b[:,0])/l[:,None])/h[:,None]],2);sv=np.linalg.svd(J,compute_uv=False)
shape={'edge':int(((er<.5)|(er>2)).sum()),'area':int(((A<.5)|(A>2)).sum()),'direction':int(((sv[:,0]>2)|(sv[:,1]<.5)).sum())}
out={'scope':__doc__,'mode':mode,'candidateSHA':H(V.tobytes()),'priorSHA':H(V0.tobytes()),'changedVertices':int(changed.sum()),'changedFaces':int(active.sum()),'completeBroad':r,'exactAffectedOrOldPairs':len(p),'actualClassifications':dict(counts),'newSourceSeparatedChildPairs':sum(x['sourceChild']=='separated'for x in newhits),'newSourceSeparatedParentPairs':len(newparents),'increasedDimension':sum(x['sourceChild']!='separated'for x in newhits),'nonsharedUnresolved':len(unc),'sharedPairs':len(ps),'sharedNew':len(sharedNew),'sharedUnresolved':len(sharedUnc),'affectedShapeViolations':shape,'releaseReady':False}
(D/(tag+'-recheck.json')).write_text(json.dumps(out,indent=2));(D/(tag+'-recheck-witness.json.gz')).write_bytes(gzip.compress(json.dumps({'newOrIncreased':newhits,'unresolved':unc,'sharedNew':sharedNew,'sharedUnresolved':sharedUnc},separators=(',',':')).encode(),mtime=0));print(out,flush=True)
