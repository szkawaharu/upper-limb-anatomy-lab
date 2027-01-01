"""Same-topology encoded triangle audit of changed posterior deltoid faces
against every other muscle and all posed bones; raw mid remains unchanged.
Exact rational classification after conservative broad phase; both parent and
child additions counted separately; no release or clinical inference."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import numpy as np,hashlib,json,sys,subprocess,re,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
G=Path('../grid1100');R=Path('/tmp/stock-midpoint0030');B=Path('../grid1030/prior-payload');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;tag=sys.argv[1];base='posterior-proximal-h3-base1030';O=G/(tag+'-contacts');O.mkdir(exist_ok=True)
def rd(p,t,h):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
def part(t,k):
 p=G/(t+'-parts');q=next(x for x in json.load(open(p/'receipt.json'))['rows']if x['id']==k);X=rd(p/f'{k}-decoded.bin','<f8',q['decodedSHA']);F=rd(p/f'{k}-faces.bin','<u4',q['facesSHA']);b=(p/f'{k}-parents.bin').read_bytes();assert H(b)==q['parentSHA'];return p,q,X,F,np.frombuffer(b,'<u4')
p0,r0,V0,F,pa=part(base,'v60DeltPost');p1,r1,V1,F1,pa1=part(tag,'v60DeltPost');assert np.array_equal(F,F1)and np.array_equal(pa,pa1)
pm,rm,M,FM,pam=part(base,'v60DeltMid');_,rm1,M1,FM1,_=part(tag,'v60DeltMid');assert rm['decodedSHA']==rm1['decodedSHA']and np.array_equal(FM,FM1)
moved=np.any(V0!=V1,axis=1);affected=np.flatnonzero(moved[F].any(1));assert len(affected)>0
bound=(np.minimum(V0[F[affected]].min((0,1)),V1[F[affected]].min((0,1))),np.maximum(V0[F[affected]].max((0,1)),V1[F[affected]].max((0,1))))
fsub=O/'affected-faces.u32';F[affected].tofile(fsub)
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones']
ns=[dict(id='rawMid',pos=str(pm/'v60DeltMid-decoded.bin'),face=str(pm/'v60DeltMid-faces.bin'),dtype='<f8',posSHA=rm['decodedSHA'],facesSHA=rm['facesSHA'],category='muscle')]
def addNeighbor(k,A,F,p,f,dtype,cat):
 if np.any(A.min(0)>bound[1])or np.any(A.max(0)<bound[0]):return dict(id=k,category=cat,bboxExcluded=True)
 ns.append(dict(id=k,pos=str(p),face=str(f),dtype=dtype,posSHA=H(A.tobytes()),facesSHA=H(F.tobytes()),category=cat));return None
excluded=[]
for q in sr['source']:
 k=q['id']
 if k=='v60DeltPost':continue
 x=pose['files'][k];y=q['files']['faces'];p=R/x['name'];f=R/'reference'/y['name'];A=rd(p,'<f4',x['sha']);AF=rd(f,'<u4',y['sha']);e=addNeighbor(k,A,AF,p,f,'<f4','stockMuscle')
 if e:excluded.append(e)
bm=json.load(open(B/'manifest.json'));assert bm['rig']['135']==rig
for k,mode in [('v59TrapUpper','lip100135'),('v59TrapMiddle','middle-clear135')]:
 q=next(x for x in bm['rows']if x['mode']==mode);A=rd(B/q['hi'],'<f4',q['highSHA']).astype(float)+rd(B/q['lo'],'<f4',q['lowSHA']).astype(float);assert H(A.tobytes())==q['decodedSHA'];f=B/q['f'];AF=rd(f,'<u4',q['facesSHA']);p=O/(k+'-candidate.f64');A.tofile(p);e=addNeighbor(k+'-candidate',A,AF,p,f,'<f8','candidateMuscle')
 if e:excluded.append(e)
ix={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
for name,fn in bones.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ix[p.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();a=vtk_to_numpy(o.GetPoints().GetData()).astype(float);A=np.c_[-(a[:,0]+14),1.7/S+a[:,2]-1341,a[:,1]+72+.08/S];AF=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');q=rig.get(name);rot=Rotation.from_quat(q['q'])if q else Rotation.identity();bp=np.asarray(q['p'])/S if q else np.zeros(3);br=np.asarray(q['rest'])/S if q else np.zeros(3);A=(rot.apply(A-br)+bp)*S
 if np.any(A.min(0)>bound[1])or np.any(A.max(0)<bound[0]):excluded.append(dict(id=name,category='bone',bboxExcluded=True));continue
 p=O/(name+'.f64');f=O/(name+'.u32');A.tofile(p);AF.tofile(f);addNeighbor(name,A,AF,p,f,'<f8','bone')
def exact(row):
 k=row['id'];self0=k=='self'
 if not self0:A=rd(row['pos'],row['dtype'],row['posSHA']);AF=rd(row['face'],'<u4',row['facesSHA'])
 def one(p,V):
  pos=p/'v60DeltPost-decoded.bin';out=O/(p.name+'-'+k+'-pairs.u32')
  exe='../contact1000/strict-triangle-f641600' if self0 or A.dtype.itemsize==8 else '../contact1000/strict-triangle-mixed1600'
  if self0:cmd=[exe,str(pos),str(p/'v60DeltPost-faces.bin'),'self',str(out)]
  else:cmd=[exe,str(pos),str(fsub),row['pos'],row['face'],str(out)]
  result=json.loads(subprocess.check_output(cmd,text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==result['exactCandidates'];out.unlink()
  @lru_cache(None)
  def a(i):return tuple(Q.from_float(float(x))for x in V[i])
  @lru_cache(None)
  def b(i):return tuple(Q.from_float(float(x))for x in (V if self0 else A)[i])
  hits=set();parent=set();un=0;FF=F if self0 else AF
  for i,j in pairs:
   i,j=int(i),int(j)
   if self0:
    if not(moved[F[i]].any()or moved[F[j]].any()):continue
   else:i=int(affected[i])
   kind,_=classifyQ([a(int(x))for x in F[i]],[b(int(x))for x in FF[j]])
   if kind=='degenerate':un+=1
   elif kind!='separated':
    hits.add(tuple(sorted((i,j)))if self0 else (i,j));parent.add(tuple(sorted((int(pa[i]),int(pa[j]))))if self0 else (int(pa[i]),j))
  return hits,parent,un
 a,ap,au=one(p0,V0);b,bp,bu=one(p1,V1);(O/(k+'-added-removed.json')).write_text(json.dumps({'addedChildPairs':sorted(b-a),'removedChildPairs':sorted(a-b),'addedParentPairs':sorted(bp-ap),'removedParentPairs':sorted(ap-bp)},separators=(',',':')));q=dict(id=k,category=row['category'],before=len(a),after=len(b),addedChild=len(b-a),removedChild=len(a-b),addedParent=len(bp-ap),removedParent=len(ap-bp),unresolved=au+bu,addedExamples=sorted(b-a)[:20]);print(q,flush=True);return q
if __name__=='__main__':
 if len(sys.argv)>2:
  rows=[exact(next(r for r in ns if r['id']==sys.argv[2]))];print(rows);sys.exit(0)
 with ProcessPoolExecutor(max_workers=3)as ex:rows=list(ex.map(exact,[dict(id='self',category='self')]+ns))
 result=dict(scope=__doc__,tag=tag,movedVertices=int(moved.sum()),affectedFaces=len(affected),rows=rows,excluded=excluded,totals={k:sum(x[k]for x in rows)for k in ['addedChild','removedChild','addedParent','removedParent','unresolved']},releaseReady=False);(O/'receipt.json').write_text(json.dumps(result,indent=2));print(result['totals'])
