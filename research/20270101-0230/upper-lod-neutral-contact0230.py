"""Exact historical upper-source neutral contact audit, all 16 neighboring muscles
and 82 source bones. The LOD is a display-only derived surface.
Count source-separated parent contacts conservatively and retain
witnesses; existing source intersections are NOT certified anatomy."""
from pathlib import Path
import sys,json,numpy as np,hashlib,subprocess,importlib.util,re,gzip,time
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import vtk
from vtk.util.numpy_support import vtk_to_numpy
H=lambda b:hashlib.sha256(b).hexdigest();G=Path('../grid0230');P=Path('../grid1400/trap');k='v59TrapUpper';tag=sys.argv[1];srcLOD=Path(sys.argv[2]);O=G/(tag+'-neutral-audit');O.mkdir(exist_ok=True);ts=time.time()
X=np.fromfile(P/'trap-rest-mm.f64','<f8').reshape(-1,3);F0=np.fromfile(P/'trap-faces.u32','<u4').reshape(-1,3);Z=np.load(srcLOD);ids=Z['sourceVertexIds'];A=X[ids];F=Z['faces'];parents=Z['retainedFaceIds'];assert len(F)==len(parents) and np.array_equal(np.unique(parents),parents)
apos=O/'lod.f64';aface=O/'lod.u32';A.astype('<f8').tofile(apos);F.astype('<u4').tofile(aface)
# exact corners retained for every material neighbor, its source IDs verified.
N=G/'raw-neighbors';rr=json.load(open(N/'muscles-all17.json'));rr['rows']=[v for v in rr['rows']if v['id']!=k];assert len(rr['rows'])==16
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={r['id']:r for r in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
entries=[dict(key=r['id'],kind='muscle',**r)for r in rr['rows']]+[dict(key=k,kind='bone',file=v,sourceSHA=ix[v[:-4]]['sha256'])for k,v in bones.items()]
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
@lru_cache(None)
def aq(i):return tuple(Q.from_float(float(v))for v in A[i])
@lru_cache(None)
def xq(i):return tuple(Q.from_float(float(v))for v in X[i])
binary='../contact1000/strict-triangle-f641600'
def work(e):
 key=e['key'];kind=e['kind'];t=time.time()
 if kind=='muscle':
  ap=N/(key+'.f64');fp=N/(key+'.u32');vbytes=ap.read_bytes();fbytes=fp.read_bytes();assert H(vbytes)==e['positionSHA']and H(fbytes)==e['faceSHA'];V=np.frombuffer(vbytes,'<f8').reshape(-1,3);Fb=np.frombuffer(fbytes,'<u4').reshape(-1,3);V=np.c_[-(V[:,0]+14),1.7/.00555+V[:,2]-1341,V[:,1]+72+.08/.00555];ap=O/(key+'-canonical.f64');V.astype('<f8').tofile(ap)
 else:
  p=Path('/tmp/atlas0530')/e['file'];assert H(p.read_bytes())==e['sourceSHA']
  read=vtk.vtkSTLReader();read.SetFileName(str(p));read.Update();o=read.GetOutput();V=vtk_to_numpy(o.GetPoints().GetData()).astype('<f8');V=np.c_[-(V[:,0]+14),1.7/.00555+V[:,2]-1341,V[:,1]+72+.08/.00555];Fb=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
  ap=O/(key+'.f64');fp=O/(key+'.u32');V.tofile(ap);Fb.tofile(fp)
 vmin=V.min(0);vmax=V.max(0);row=dict(key=key,kind=kind,sourceSHA=e['sourceSHA'],vertices=len(V),faces=len(Fb),newPairs=0,oldPairs=0,unresolved=0,rawSourceContactPairs=None,rawSourceContactFaceIds=[],newWitnesses=[])
 if (np.any(vmax<X.min(0))or np.any(vmin>X.max(0))):
  row.update(disjointAABB=True,rawSourceContactPairs=0,seconds=time.time()-t);return row
 @lru_cache(None)
 def vq(i):return tuple(Q.from_float(float(v))for v in V[i])
 def tri(v,f):return [v(int(i))for i in f]
 def native(aa,ff,p):
  a=json.loads(subprocess.check_output([binary,str(aa),str(ff),str(ap),str(fp),str(p)],text=True));out=np.fromfile(p,'<u4').reshape(-1,2);assert a['exactCandidates']==len(out);return a,out
 # Baseline raw intersection pairs, cached identically across LOD trials.
 baseline=G/'neutral-upper-historical-contact-cache';baseline.mkdir(exist_ok=True);bp=baseline/(key+'.json.gz')
 if bp.exists():
  h=json.load(gzip.open(bp,'rt'));assert h['sourceSHA']==e['sourceSHA']and h['rawLowerSHA']==H(X.tobytes())and h['neighborFaceSHA']==H(Fb.tobytes())and h['neighborPositionSHA']==H(V.tobytes())
  rawSet=set(tuple(a)for a in h['contactPairs']);rawBad=h['unresolved'];br=h['broad']
 else:
  br,pr=native(P/'trap-rest-mm.f64',P/'trap-faces.u32',baseline/(key+'.pairs.u32'));rawSet=set();rawBad=0
  for i,j in pr:
   i,j=int(i),int(j);c,_=classifyQ(tri(xq,F0[i]),tri(vq,Fb[j]));
   if c=='degenerate':rawBad+=1
   elif c!='separated':rawSet.add((i,j))
  h=dict(sourceSHA=e['sourceSHA'],rawLowerSHA=H(X.tobytes()),neighborFaceSHA=H(Fb.tobytes()),neighborPositionSHA=H(V.tobytes()),broad=br,contactPairs=sorted(rawSet),unresolved=rawBad);bp.write_bytes(gzip.compress(json.dumps(h,separators=(',',':')).encode(),mtime=0))
 broad,pairs=native(apos,aface,O/(key+'-pairs.u32'));classes=Counter();new=[];old=0;bad=0;actual=set()
 for i,j in pairs:
  i,j=int(i),int(j);q,_=classifyQ(tri(aq,F[i]),tri(vq,Fb[j]));classes[q]+=1
  if q=='separated':continue
  if q=='degenerate':bad+=1;continue
  pa=int(parents[i]);actual.add((pa,j))
  if (pa,j) in rawSet:old+=1
  else:new.append(dict(lodFace=i,sourceParent=pa,neighborFace=j,kind=q,sourceVertices=F0[pa].tolist(),lodSourceVertices=ids[F[i]].tolist()))
 row.update(disjointAABB=False,rawBroad=br,broad=broad,classes=dict(classes),rawSourceContactPairs=len(rawSet),rawSourceContactFaceIds=sorted({p for p,j in rawSet}),newPairs=len(new),oldPairs=old,rawRemovedPairs=len(rawSet-actual),unresolved=bad+rawBad,newWitnesses=new,seconds=time.time()-t)
 print(key,kind,'raw',len(rawSet),'new',len(new),'old',old,'bad',bad+rawBad,round(time.time()-t,2),flush=True);return row
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4)as ex: rows=list(ex.map(work,entries))
 w=dict(scope=__doc__,candidate=tag,sourceLodSHA=H(srcLOD.read_bytes()),sourceLowerSHA=H(X.tobytes()),muscles=len(rr['rows']),bones=len(bones),rows=rows,totals={k:sum(r[k]for r in rows)for k in ['newPairs','oldPairs','unresolved','rawSourceContactPairs']},status='research only',releaseReady=False,seconds=time.time()-ts)
 (G/(tag+'-neutral-contact0230.json.gz')).write_bytes(gzip.compress(json.dumps(w,separators=(',',':')).encode(),mtime=0));small={**w,'rows':[{k:v for k,v in r.items()if k not in ['rawSourceContactFaceIds','newWitnesses']} for r in rows]};(G/(tag+'-neutral-contact-summary0230.json')).write_text(json.dumps(small,indent=2));print(w['totals'],flush=True)
