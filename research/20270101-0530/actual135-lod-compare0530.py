"""At the same measured135° body, compare lower-trap raw vs new LOD,
with fixed actual raw upper/middle and direct deltoids (archived typed
uploads verified), 12 other stock neighbors. Exact ALL intersecting
lower-parent / fixed-neighbor-child identities (not source-filtered).
Independent reciprocal point depth. Research only, no continuum claim."""
from pathlib import Path
import json,hashlib,numpy as np,subprocess,gzip,sys,time,importlib.util
from fractions import Fraction as Q
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();D=Path('../grid1400');G=Path('../grid0300');P=G/'trap-three-high-visual-payload';O=G/'newlod135-fixed-actual0530';O.mkdir(exist_ok=True)
rt='lower-visible-seam-a135-interguard2-0330';lt='lower-lod-all-pose-a135-0530'
m=json.load(open(P/'manifest.json'));stock=Path('/tmp/stock-broad0300');r=json.load(open(stock/'receipt.json'));pose=next(x for x in r['poses'] if x['angle']==135);assert m['rig']['135']==pose['meta']['bones'] and r['allPassed']
rows=[]
def read(path,dtype,sha):
 b=Path(path).read_bytes();assert H(b)==sha;return np.frombuffer(b,dtype).reshape(-1,3)
for st in r['source']:
 k=st['id']
 if k=='v59TrapLower':continue
 found=next((q for q in m['rows'] if q['kind']==k and q['mode'] in ['raw135','pose-135']),None)
 if found:
  hi=read(P/found['hi'],'<f4',found['highSHA']);lo=read(P/found['lo'],'<f4',found['lowSHA']);V=hi.astype(float)+lo.astype(float);assert H(V.tobytes())==found['decodedSHA'];face=P/found['f'];F=read(face,'<u4',found['facesSHA']);p=O/(k+'.f64');V.tofile(p)
 else:
  q=pose['files'][k];p=stock/q['name'];V=read(p,'<f4',q['sha']);q=st['files']['faces'];face=stock/'reference'/q['name'];F=read(face,'<u4',q['sha'])
 rows.append(dict(id=k,position=str(p),faces=str(face),dtype=str(V.dtype),positionSHA=H(V.tobytes()),facesSHA=H(F.tobytes()),actualChart=bool(found)))
assert len(rows)==16 and sum(x['actualChart'] for x in rows)==4
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def source(tag):
 p=D/(tag+'-part');q=json.load(open(p/'receipt.json'))
 pos=p/'lower-decoded.bin';faces=p/'lower-faces.bin'
 v=read(pos,'<f8',q['decodedSHA']);f=read(faces,'<u4',q['facesSHA'])
 b=(p/'lower-parents.bin').read_bytes();assert H(b)==q['parentSHA'];pa=np.frombuffer(b,'<u4');assert len(pa)==len(f)
 return p,q,v,f,pa
def audit(n):
 k=n['id'];b=read(n['position'],n['dtype'],n['positionSHA']);fb=read(n['faces'],'<u4',n['facesSHA'])
 def one(tag):
  p,q,v,f,pa=source(tag);out=O/f'{tag}-{k}-pairs.u32'
  binary='../contact1000/strict-triangle-f641600' if b.dtype.itemsize==8 else '../contact1000/strict-triangle-mixed1600'
  proof=json.loads(subprocess.check_output([binary,str(p/'lower-decoded.bin'),str(p/'lower-faces.bin'),n['position'],n['faces'],str(out)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==proof['exactCandidates']
  @lru_cache(None)
  def a(i):return tuple(Q.from_float(float(x))for x in v[i])
  @lru_cache(None)
  def h(i):return tuple(Q.from_float(float(x))for x in b[i])
  hits=set();un=0
  for i,j in pairs:
   i,j=int(i),int(j);kind,_=classifyQ([a(int(x))for x in f[i]],[h(int(x))for x in fb[j]])
   if kind=='degenerate':un+=1
   elif kind!='separated':hits.add((int(pa[i]),j))
  return hits,un,len(pairs)
 X,xu,xc=one(rt);Y,yu,yc=one(lt);q=dict(id=k,actualChart=n['actualChart'],before=len(X),after=len(Y),added=len(Y-X),removed=len(X-Y),unresolved=xu+yu,rawChildCandidates=xc,lodChildCandidates=yc,positionSHA=n['positionSHA'],facesSHA=n['facesSHA'],addedExamples=sorted(Y-X)[:30],removedExamples=sorted(X-Y)[:30]);print(q,flush=True);return q
def reciprocal():
 _,_,v0,f0,_=source(rt);_,_,v1,f1,_=source(lt);v0=v0/S;v1=v1/S;lo=np.minimum(v0.min(0),v1.min(0))-.25;hi=np.maximum(v0.max(0),v1.max(0))+.25
 spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
 res=[]
 with nd.Mesh(v0,f0)as M0,nd.Mesh(v1,f1)as M1:
  for n in rows:
   V=read(n['position'],n['dtype'],n['positionSHA']).astype(float)/S;F=read(n['faces'],'<u4',n['facesSHA']);ii=np.flatnonzero(((V[F].min(1)<=hi)&(V[F].max(1)>=lo)).all(1));I=np.unique(F[ii]);E=np.unique(np.sort(F[ii][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);P=np.vstack([V[I],V[E].mean(1),V[F[ii]].mean(1)]);P=P[((P>=lo)&(P<=hi)).all(1)]
   q=dict(id=n['id'],points=len(P),worsened=0,uncertain=0,newlyInside=0,beforeAdverse=0,afterAdverse=0)
   if len(P):
    d0,_,_,fl0,_=M0.query(P,threads=4);d1,_,_,fl1,_=M1.query(P,threads=4);x=np.maximum(-d0,0);y=np.maximum(-d1,0)
    q.update(worsened=int((y>np.maximum(x,.005)+1e-6).sum()),uncertain=int((((fl0!=0)&(abs(d0)>1e-6))|((fl1!=0)&(abs(d1)>1e-6))).sum()),newlyInside=int(((y>.005)&(x<=.005)).sum()),beforeAdverse=int((x>.005).sum()),afterAdverse=int((y>.005).sum()))
   res.append(q);print('reciprocal',q,flush=True)
 return res
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4)as p:exact=list(p.map(audit,rows))
 res=reciprocal();q=dict(scope=__doc__,raw=rt,lod=lt,exactRows=exact,reciprocalRows=res,exactTotals={k:sum(x[k]for x in exact) for k in ['before','after','added','removed','unresolved']},reciprocalTotals={k:sum(x[k]for x in res)for k in ['points','worsened','uncertain','newlyInside','beforeAdverse','afterAdverse']},releaseReady=False)
 (O/'receipt.json').write_text(json.dumps(q,indent=2));print(q['exactTotals'],q['reciprocalTotals'],flush=True)
