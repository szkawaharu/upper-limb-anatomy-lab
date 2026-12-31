"""Same-topology exact fixed-neighbor and reciprocal numerical guard for
a localized middle-deltoid H3 trial. Test all actual posed child/source
parent contacts and matched reciprocal depths. Bone source overlap reserve
unchanged. No clinical or release claim."""
from pathlib import Path
import json,hashlib,numpy as np,subprocess,gzip,sys,time,importlib.util,re,vtk
from fractions import Fraction as Q
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();D=Path('../grid1400');G=Path('../grid0400');stock=Path('/tmp/stock-broad0300')
base='deltoid-humerus-localh3-base-b0400';tag=sys.argv[1];O=G/(tag+'-audit0530');O.mkdir(exist_ok=True)
def rd(p,t,h):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
def loadpart(tag,k='v60DeltMid'):
 P=D/(tag+'-parts');q=next(x for x in json.load(open(P/'receipt.json'))['rows']if x['id']==k)
 v=rd(P/f'{k}-decoded.bin','<f8',q['decodedSHA']);f=rd(P/f'{k}-faces.bin','<u4',q['facesSHA']);b=(P/f'{k}-parents.bin').read_bytes();assert H(b)==q['parentSHA'];pa=np.frombuffer(b,'<u4')
 X=rd(P/f'{k}-source-mm.bin','<f8',q['sourceMmSHA']);return P,q,v,f,pa,X
A,qa,V0,F,pa,src=loadpart(base);B,qb,V1,F1,pb,src1=loadpart(tag)
assert np.array_equal(F,F1) and np.array_equal(pa,pb) and np.array_equal(src,src1)
_,post0,_,_,_,_=loadpart(base,'v60DeltPost');_,post1,_,_,_,_=loadpart(tag,'v60DeltPost');assert post0['decodedSHA']==post1['decodedSHA']
srcOrig=rd(A/'v60DeltMid-source-original.bin','<f8',qa['sourceWorldOrMmSHA']);rawF=rd(A/'v60DeltMid-source-faces.bin','<u4',qa['sourceFacesSHA']);srcOrig=np.c_[-(srcOrig[:,0]+14),1.7/S+srcOrig[:,2]-1341,srcOrig[:,1]+72+.08/S]
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
P=Path('../grid0300/trap-three-high-visual-payload');m=json.load(open(P/'manifest.json'));r=json.load(open(stock/'receipt.json'));pose=next(x for x in r['poses']if x['angle']==135);assert m['rig']['135']==pose['meta']['bones'] and r['allPassed'];rig=pose['meta']['bones']
ns=[]
for st in r['source']:
 k=st['id']
 if k=='v60DeltMid':continue
 if k=='v60DeltPost':
  f=A/f'{k}-faces.bin';p=A/f'{k}-decoded.bin';F0=rd(f,'<u4',post0['facesSHA']);v=rd(p,'<f8',post0['decodedSHA']);closed=True
 elif k=='v59TrapLower':
  tag0='lower-visible-seam-a135-interguard2-0330';p0=D/(tag0+'-part');q=json.load(open(p0/'receipt.json'));f=p0/'lower-faces.bin';p=p0/'lower-decoded.bin';v=rd(p,'<f8',q['decodedSHA']);F0=rd(f,'<u4',q['facesSHA']);closed=True
 elif k in ['v59TrapUpper','v59TrapMiddle']:
  q=next(x for x in m['rows']if x['kind']==k and x['mode']=='raw135');v=rd(P/q['hi'],'<f4',q['highSHA']).astype(float)+rd(P/q['lo'],'<f4',q['lowSHA']).astype(float);assert H(v.tobytes())==q['decodedSHA'];f=P/q['f'];F0=rd(f,'<u4',q['facesSHA']);p=O/(k+'.f64');v.tofile(p);closed=True
 else:
  q=pose['files'][k];p=stock/q['name'];v=rd(p,'<f4',q['sha']);q=st['files']['faces'];f=stock/'reference'/q['name'];F0=rd(f,'<u4',q['sha']);closed=False
 ns.append(dict(id=k,pos=str(p),faces=str(f),dtype=str(v.dtype),posSHA=H(v.tobytes()),facesSHA=H(F0.tobytes()),closed=closed))
assert len(ns)==16
def exact(n):
 k=n['id'];self0=k=='self'
 if not self0:
  v=rd(n['pos'],n['dtype'],n['posSHA']);f=rd(n['faces'],'<u4',n['facesSHA'])
 def one(P,X,q):
  v2=X if self0 else v;f2=F if self0 else f
  op=O/(P.name+'-'+k+'-pairs.u32');binary='../contact1000/strict-triangle-f641600' if v2.dtype.itemsize==8 else '../contact1000/strict-triangle-mixed1600'
  cmd=[binary,str(P/'v60DeltMid-decoded.bin'),str(P/'v60DeltMid-faces.bin'),'self',str(op)]if self0 else [binary,str(P/'v60DeltMid-decoded.bin'),str(P/'v60DeltMid-faces.bin'),n['pos'],n['faces'],str(op)]
  p=json.loads(subprocess.check_output(cmd,text=True));pairs=np.fromfile(op,'<u4').reshape(-1,2);assert len(pairs)==p['exactCandidates']
  @lru_cache(None)
  def a(i):return tuple(Q.from_float(float(z))for z in X[i])
  @lru_cache(None)
  def b(i):return tuple(Q.from_float(float(z))for z in v2[i])
  hit=set();un=0
  for i,j in pairs:
   i,j=int(i),int(j);kind,_=classifyQ([a(int(x))for x in F[i]],[b(int(x))for x in f2[j]])
   if kind=='degenerate':un+=1
   elif kind!='separated':
    if self0:hit.add(tuple(sorted((int(pa[i]),int(pa[j])))))
    else:hit.add((int(pa[i]),j))
  return hit,un
 x,xu=one(A,V0,qa);y,yu=one(B,V1,qb);q=dict(neighbor=k,before=len(x),after=len(y),added=len(y-x),removed=len(x-y),unresolved=xu+yu,addedExamples=sorted(y-x)[:20],removedExamples=sorted(x-y)[:20]);print(q,flush=True);return q
def loadnd():
 spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd);return nd
def makeSamples(V,F,idx=None):
 F=F if idx is None else F[idx]
 I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 return np.vstack([V[I],V[E].mean(1),V[F].mean(1)])
def totals(d0,d1,fl0,fl1,ds=None,fls=None,t=.005):
 reserve=0 if ds is None else np.maximum(-ds,0)
 x=np.maximum(-d0,0)-reserve;y=np.maximum(-d1,0)-reserve
 uncertain=((fl0!=0)&(abs(d0)>1e-6))|((fl1!=0)&(abs(d1)>1e-6))
 if ds is not None:uncertain|=(fls!=0)&(abs(ds)>1e-6)
 return dict(points=len(x),worsened=int((y>np.maximum(x,t)+1e-6).sum()),uncertain=int(uncertain.sum()),newlyAdverse=int(((y>t)&(x<=t)).sum()),beforeAdverse=int((x>t).sum()),afterAdverse=int((y>t).sum()),improved=int((y<x-1e-6).sum()),maxBefore=float(x.max(initial=0)),maxAfter=float(y.max(initial=0)),maxWorsening=float((y-np.maximum(x,t)).max(initial=0)))
def muscle():
 nd=loadnd();v0=V0/S;v1=V1/S;lo=np.minimum(v0.min(0),v1.min(0))-.25;hi=np.maximum(v0.max(0),v1.max(0))+.25;rows=[]
 p0=makeSamples(v0,F);p1=makeSamples(v1,F)
 with nd.Mesh(v0,F)as M0,nd.Mesh(v1,F)as M1:
  for n in ns:
   v=rd(n['pos'],n['dtype'],n['posSHA']).astype(float)/S;f=rd(n['faces'],'<u4',n['facesSHA']);ii=np.flatnonzero(((v[f].min(1)<=hi)&(v[f].max(1)>=lo)).all(1));P=makeSamples(v,f,ii);P=P[((P>=lo)&(P<=hi)).all(1)]
   if len(P):
    d0,_,_,fl0,_=M0.query(P,threads=3);d1,_,_,fl1,_=M1.query(P,threads=3);q=dict(neighbor=n['id'],direction='fixedToMid',**totals(d0,d1,fl0,fl1));rows.append(q);print(q,flush=True)
   if n['closed']:
    # Known closed actual meshes may serve signed-depth targets; stock open meshes may not.
    lo1=v.min(0)-.25;hi1=v.max(0)+.25;sel=(((p0>=lo1)&(p0<=hi1)).all(1)|((p1>=lo1)&(p1<=hi1)).all(1))
    if sel.any():
     with nd.Mesh(v,f)as M:d0,_,_,fl0,_=M.query(p0[sel],threads=3);d1,_,_,fl1,_=M.query(p1[sel],threads=3)
     q=dict(neighbor=n['id'],direction='midToFixed',**totals(d0,d1,fl0,fl1));rows.append(q);print(q,flush=True)
 return rows
def bones():
 nd=loadnd();v0=V0/S;v1=V1/S;p0=makeSamples(v0,F);p1=makeSamples(v1,F);pSrc=makeSamples(src,F);lo=np.minimum(v0.min(0),v1.min(0))-1;hi=np.maximum(v0.max(0),v1.max(0))+1;rows=[]
 atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={x['id']:x for x in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bs={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bs.update({x['id']:x['file']for x in mm});assert len(bs)==82
 with nd.Mesh(srcOrig,rawF)as S0,nd.Mesh(v0,F)as M0,nd.Mesh(v1,F)as M1:
  for bone,fn in bs.items():
   f=Path('/tmp/atlas0530')/fn;assert H(f.read_bytes())==ix[f.stem]['sha256'];rd0=vtk.vtkSTLReader();rd0.SetFileName(str(f));rd0.Update();o=rd0.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];K=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
   rr=rig.get(bone);rot=Rotation.from_quat(rr['q'])if rr else Rotation.identity();bp=np.asarray(rr['p'])/S if rr else np.zeros(3);br=np.asarray(rr['rest'])/S if rr else np.zeros(3);Q0=rot.inv().apply(p0-bp)+br;Q1=rot.inv().apply(p1-bp)+br;loB=V.min(0)-1;hiB=V.max(0)+1;sel=(((Q0>=loB)&(Q0<=hiB)).all(1)|((Q1>=loB)&(Q1<=hiB)).all(1))
   if sel.any():
    with nd.Mesh(V,K)as M:
     ds,_,_,fls,_=M.query(pSrc[sel],threads=3);d0,_,_,fl0,_=M.query(Q0[sel],threads=3);d1,_,_,fl1,_=M.query(Q1[sel],threads=3)
    q=dict(bone=bone,direction='midToBone',**totals(d0,d1,fl0,fl1,ds,fls,t=.1));rows.append(q);print(q,flush=True)
   Z=rot.apply(V-br)+bp;I=np.flatnonzero(((Z[K].min(1)<=hi)&(Z[K].max(1)>=lo)).all(1));a=makeSamples(V,K,I);b=makeSamples(Z,K,I);sel=((b>=lo)&(b<=hi)).all(1)
   if sel.any():
    ds,_,_,fls,_=S0.query(a[sel],threads=3);d0,_,_,fl0,_=M0.query(b[sel],threads=3);d1,_,_,fl1,_=M1.query(b[sel],threads=3);q=dict(bone=bone,direction='boneToMid',**totals(d0,d1,fl0,fl1,ds,fls,t=.1));rows.append(q);print(q,flush=True)
 return rows
if __name__=='__main__':
 mode=sys.argv[2]
 if mode=='exact':
  with ProcessPoolExecutor(max_workers=3)as pool:rows=list(pool.map(exact,[dict(id='self')]+ns))
  q=dict(scope=__doc__,rows=rows,totals={k:sum(x[k]for x in rows)for k in ['added','removed','unresolved']},releaseReady=False)
 elif mode in ['muscle','bone']:
  rows=muscle() if mode=='muscle'else bones();q=dict(scope=__doc__,rows=rows,totals={k:sum(x[k]for x in rows)for k in ['points','worsened','uncertain','newlyAdverse','beforeAdverse','afterAdverse','improved']},releaseReady=False)
 else:raise ValueError(mode)
 (O/(mode+'.json')).write_text(json.dumps(q,indent=2));print(q['totals'],flush=True)
