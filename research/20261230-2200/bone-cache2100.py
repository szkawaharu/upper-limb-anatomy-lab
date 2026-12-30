"""All 82 fixed atlas bones, changed native pair faces, independently
adaptive paired barycentric depth enclosure against exact source rest at the
original low-angle rig. Cache a conservative per-face upper bound and reuse
only when same-bone-local vertex displacement plus prior bound stays
inside the unchanged 0.1 mm limit. No continuous/clinical qualification."""
from pathlib import Path
import numpy as np,json,hashlib,sys,re,time
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
R=Path('research');D=Path(sys.argv[4]);BAS=Path('../../work0800/results');O=Path('../results');P=Path('/tmp/native-lat-field0200');S=.00555;s=S;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();AT=Path('/tmp/atlas0530')
m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
mode=sys.argv[1];variant=sys.argv[2];angle=float(sys.argv[3]);p=D/f'{mode}-decoded.bin'
partition=np.load(D/('common-source-partition1200.npz' if variant=='conforming'else 'compact-common-partition1200.npz'))
F=partition['faces'].astype(int);parents=partition['parent'];base=np.load(D/f'conforming-common-{mode}1200-diagnostic.npz');X=base['source64'];X=X if variant=='conforming'else X[partition['used']];raw=np.fromfile(p,'<f8').reshape(-1,3);assert len(raw)==len(X);z=raw.astype(float)/S;ff=F
# Exact original atlas reference and actual model control pose. Candidate
# and reference are the same native source faces; unrelated high-angle
# tested shape is not a baseline.
changed=np.arange(len(F));rest=X[F];new=z[F];staticLo=new.min(1);staticHi=new.max(1);started=time.time();print('faces',len(changed),'angle',angle,flush=True)
# Full bone scan on newly measured pose.
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};assert atlas['allPassed']
bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones.update({r['id']:r['file']for r in man});assert len(bones)==82
rig=json.load(open(Path('../../work1630/rig-025-050-bones1630.json' if angle<=.5 else '../../work2200advance/rig-merged2200.json')))[f'{angle:.12g}'];identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
def sd(b,pts):
 if not len(pts):return np.empty(0)
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(pts));b.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(pts),deep=False),u);return vtk_to_numpy(u).copy()
def split(t,edge):
 i=np.arange(len(t));j=edge;k=(edge+1)%3;l=(edge+2)%3;a=t[i,j];b=t[i,k];c=t[i,l];m=(a+b)*.5;return np.stack([np.stack([a,m,c],1),np.stack([m,b,c],1)],1).reshape(-1,3,3)
def audit(b,T,U,I,bound):
 bad=set();unc=set();cells=0;maxObs=0.;maxBound=0.;tol=.1;reserve=.00001
 for depth in range(35):
  if not len(I):break
  cells+=len(I)
  if cells>5000000:unc.update(I.tolist());break
  # Lipschitz bound on pointwise displacement gives rigorous numerical
  # sufficient condition independent of signed distance sampling.
  disp=N(U-T).max(1)+reserve;easy=disp<=tol;np.maximum.at(bound,I[easy],disp[easy]);maxBound=max(maxBound,float(disp[easy].max(initial=0)));T,U,I,disp=T[~easy],U[~easy],I[~easy],disp[~easy]
  if not len(I):break
  c=T.mean(1);d=U.mean(1);rt=N(T-c[:,None]).max(1);ru=N(U-d[:,None]).max(1);d1=sd(b,d);d0=sd(b,c);obs=np.maximum(-d1,0)-np.maximum(-d0,0);mx=np.minimum(np.maximum(-d1+ru+reserve,0)-np.maximum(-d0-rt-reserve,0),disp);maxObs=max(maxObs,float(obs.max(initial=0)));good=mx<=tol;np.maximum.at(bound,I[good],mx[good]);maxBound=max(maxBound,float(mx[good].max(initial=0)));fail=obs>tol+reserve;bad.update(I[fail].tolist());keep=~(good|fail);keep=keep & ~np.isin(I,list(bad)) if bad else keep
  if not keep.any():break
  if depth==34:unc.update(I[keep].tolist());break
  T=T[keep];U=U[keep];I=I[keep];edge=np.argmax(N(T[:,[1,2,0]]-T)+N(U[:,[1,2,0]]-U),1);T=split(T,edge);U=split(U,edge);I=np.repeat(I,2)
 bound[list(bad|unc)]=np.inf
 return {'violating':len(bad),'unresolved':len(unc-bad),'violationIDs':sorted(bad),'unresolvedIDs':sorted(unc-bad),'cells':cells,'maxObservedExtraMm':maxObs,'maxCertifiedUpperMm':maxBound}
cache=Path(sys.argv[5]);cache.mkdir(exist_ok=True,parents=True);reuse=len(sys.argv)>6
sourceIdentity={'mode':mode,'variant':variant,'facesSHA':H(F.astype('<u4').tobytes()),'parentsSHA':H(parents.tobytes()),'sourceSHA':H(X.tobytes()),'boneManifestSHA':H((R/'20261230-0330/atlas-receipt0330.json').read_bytes()),'limitMm':.1,'numericalReserveMm':.00001}
rigSHA=H(json.dumps(rig,sort_keys=True,separators=(',',':')).encode())
anchors=[]
def cache_anchor(former,prevPath,prevAngle):
 former=Path(former);prevPath=Path(prevPath);prior=json.load(open(former/'receipt.json'));assert prior['sourceIdentity']==sourceIdentity and prior['allPassed'] and len(prior['rows'])==82 and prior['candidateSHA']==H(prevPath.read_bytes())
 prev=np.fromfile(prevPath,'<f8').reshape(-1,3)/S;assert prev.shape==z.shape
 rprev=json.load(open('../../work2200advance/rig-merged2200.json'))[f'{prevAngle:.12g}'];assert prior['rigSHA']==H(json.dumps(rprev,sort_keys=True,separators=(',',':')).encode())
 return former,prev,rprev,{q['bone']:q for q in prior['rows']}
if reuse:
 anchors.append(cache_anchor(sys.argv[6],sys.argv[7],float(sys.argv[8])))
 # A second separately accepted endpoint can independently bound each face.
 # Taking the minimum of conservative bounds cannot lower the acceptance rule.
 if 1.125<angle<1.1875 and float(sys.argv[8])==1.125:
  d=Path('../../work2130higher' if mode=='fixed' else '../../work2130bonefix')
  anchors.append(cache_anchor(d/f'bone-cache-{mode}',d/f'prism-pose-1.1875/{mode}-decoded.bin',1.1875))
res={'scope':__doc__,'candidate':p.name,'candidateSHA':H(p.read_bytes()),'sourceIdentity':sourceIdentity,'rigSHA':rigSHA,'changedFaces':len(changed),'rows':[],'releaseReady':False,'reuse':reuse,'verifiedCacheAnchorCount':len(anchors)}

for name,fn in bones.items():
 data=(AT/fn).read_bytes();rr=ids0[fn[:-4]];assert H(data)==rr['sha256'] and hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==rr['gitBlobSha1']
 num=int(np.frombuffer(data,'<u4',count=1,offset=80)[0]);dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);v=np.frombuffer(data,dt,count=num,offset=84)['v'].reshape(-1,3).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];lo=v.min(0);hi=v.max(0)
 r=rig.get(name,identity);rot=Rotation.from_quat(r['q']);p0=np.asarray(r['p'])/S;r0=np.asarray(r['rest'])/S
 def tr(a):return (rot.inv().apply(a.reshape(-1,3)-p0)+r0).reshape(-1,3,3)
 if r==identity:
  u=new;uLo=staticLo;uHi=staticHi
 else:
  uv=rot.inv().apply(z-p0)+r0;u=uv[F];uLo=u.min(1);uHi=u.max(1)
  # Exact operation identity against original duplicated-vertex transform.
  jj=np.arange(0,len(F),617);assert np.array_equal(u[jj],tr(new[jj]))
 mask=((uLo<=hi)&(lo<=uHi)).all(1);row={'bone':name,'sourceSHA':H(data),'candidateOverlap':int(mask.sum())}
 if mask.any():
  b=Bone(fn,identity);assert np.array_equal(lo,b.lo)and np.array_equal(hi,b.hi);ed=vtk.vtkFeatureEdges();ed.SetInputData(b.poly);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0
  row['closedManifold']=closed
  if closed:
   bound=np.full(len(F),-np.inf);bound[~mask]=0.;todo=mask.copy();cached=0;cachedUpper=0.
   if reuse:
    candidates=[]
    actual=(rot.inv().apply(z-p0)+r0) if r!=identity else z
    for former,prev,rprev,previousRows in anchors:
     q=previousRows[name];assert q['sourceSHA']==H(data);pbound=former/q['boundFile'];assert H(pbound.read_bytes())==q['boundSHA'];c=np.load(pbound);ii=c['indices'];upper=c['upper'];assert len(ii)==q['candidateOverlap'] and np.all(np.diff(ii)>0) and np.all(np.isfinite(upper)) and np.all(upper<=.1)
     U0=np.zeros(len(F));U0[ii]=np.maximum(upper,0.)
     rr=rprev.get(name,identity);rp=np.asarray(rr['p'])/S;rt=np.asarray(rr['rest'])/S
     pv=Rotation.from_quat(rr['q']).inv().apply(prev-rp)+rt if rr!=identity else prev
     drift=np.nextafter(N(actual-pv)[F].max(1)+.00001,np.inf);candidate=np.nextafter(U0+drift,np.inf)
     candidates.append(candidate)
    candidate=np.minimum.reduce(candidates);take=mask&(candidate<=.1);todo[take]=False;bound[take]=candidate[take];cached=int(take.sum());cachedUpper=float(bound[take].max(initial=0))
   row['restRelative']=audit(b,rest[todo],u[todo],changed[todo],bound);row['priorPoseRelative']=row['restRelative'];row['violatingOriginalParents']=sorted(np.unique(parents[row['restRelative']['violationIDs']]).tolist());row['unresolvedOriginalParents']=sorted(np.unique(parents[row['restRelative']['unresolvedIDs']]).tolist())
   row['cachedCertifiedFaces']=cached;row['newlyAuditedFaces']=int(todo.sum());row['cachedUpperMm']=cachedUpper
   # Each covered face has a maximum over all certified terminal barycentric cells.
   ids=changed[mask];upper=np.maximum(bound[ids],0.);assert np.all(np.isfinite(upper)) if not(row['restRelative']['violating']or row['restRelative']['unresolved'])else True
   if not(row['restRelative']['violating']or row['restRelative']['unresolved']):assert np.all(upper<=.1)

  else:row['restRelative']=row['priorPoseRelative']={'violating':0,'unresolved':int(mask.sum()),'unresolvedIDs':changed[mask].tolist(),'cells':0}
  print(name,'overlap',row['candidateOverlap'],'rest',row['restRelative']['violating'],row['restRelative']['unresolved'],'prior',row['restRelative'].get('maxObservedExtraMm'),row['restRelative'].get('maxCertifiedUpperMm'),flush=True)
 else:row['restRelative']=row['priorPoseRelative']={'violating':0,'unresolved':0,'cells':0}
 # A nonoverlap closed AABB gives zero added depth; no cache grant for any unresolved overlap.
 if not mask.any():ids=np.empty(0,dtype=int);upper=np.empty(0,dtype=float)
 elif not row.get('closedManifold',False):ids=changed[mask];upper=np.full(len(ids),np.inf)
 fn0=f'{name}.npz';f=cache/fn0;np.savez_compressed(f,indices=ids,upper=upper);row['boundFile']=fn0;row['boundSHA']=H(f.read_bytes())
 res['rows'].append(row);(cache/'receipt.json').write_text(json.dumps(res,indent=2))
res['sourceParentCoverage']=int(np.unique(parents).size);res['summary']={key:{k:sum(r[key][k]for r in res['rows'])for k in ['violating','unresolved','cells']}for key in ['restRelative']};res['seconds']=time.time()-started;print('COMPLETE',res['summary'],len(res['rows']),res['seconds'],flush=True);res['allPassed']=len(res['rows'])==82 and res['summary']['restRelative']['violating']==0 and res['summary']['restRelative']['unresolved']==0;res['cachedCertifiedFaces']=sum(r.get('cachedCertifiedFaces',0)for r in res['rows']);(cache/'receipt.json').write_text(json.dumps(res,indent=2))
