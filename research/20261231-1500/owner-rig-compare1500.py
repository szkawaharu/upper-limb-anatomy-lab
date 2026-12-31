"""Audit existing source-bound rigid owner points under previously recorded
alternative shoulder bone rigs. No new attachment, rotation or translation
hypothesis: fixed-marker and alternate AC point/normal samples retained
separately. Whole82 source depth reserve checks are point diagnostics,
not surface, continuous motion, clinical or release proof."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,re,time,copy
import vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial.transform import Rotation as Rot
from scipy.interpolate import PchipInterpolator
D=Path('../grid1500');R=Path('/tmp/stock-component1000');N=Path('../grid1400/neighbor-raw1430');T=Path('../grid1400/trap');Q=Path('../work0730/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];poses={p['angle']:p for p in sr['poses']};angles=[0,30,60,90,135,171];assert set(angles)==set(poses)
html=Path('index.html').read_text();specs={a:(d,e)for a,b,c,d,e in re.findall(r"\{id:'(v\d+\w+)',file:'([^']+)',bytes:(\d+),a:'([^']+)',b:'([^']+)'",html)};assert len(specs)==17
def tx(k,x,rig):
 if k=='trunk':return x.copy()
 b=rig[k];return Rot.from_quat(b['q']).apply(x-np.array(b['rest'])/S)+np.array(b['p'])/S
def inv(k,x,rig):
 if k=='trunk':return x
 b=rig[k];return Rot.from_quat(b['q']).inv().apply(x-np.array(b['p'])/S)+np.array(b['rest'])/S
def read(p,t,sha=None):
 b=p.read_bytes()
 if sha:assert H(b)==sha,(p,sha)
 return np.frombuffer(b,t)
groups=[];checks=[];arrays=[];ownerIds=[];labels=[];ownerCode={'trunk':0,'clavicle':1,'scapula':2,'humerus':3};sourceByK={}
def addgroup(name,muscle,owner,x,ids,sourceKind,provenance):
 if not len(x):return
 assert owner in ownerCode and len(x)==len(ids)
 arrays.append(x);ownerIds.extend([ownerCode[owner]]*len(x));labels.append(np.full(len(x),len(groups),int));groups.append({'name':name,'muscle':muscle,'owner':owner,'pointCount':len(x),'sourceKind':sourceKind,'sourceMmSHA':H(x.tobytes()),'sourceIndexSHA':H(np.asarray(ids,dtype='<u4').tobytes()),'provenance':provenance})
for s in sr['source']:
 k=s['id'];p=s['files'];x=read(R/'reference'/p['rest']['name'],'<f4',p['rest']['sha']).reshape(-1,3).astype(float)/S;w=read(R/'reference'/p['weights']['name'],'<f4',p['weights']['sha']);assert len(x)==len(w);sourceByK[k]=(s,x,w)
 for i,owner in enumerate(specs[k]):
  ids=np.flatnonzero(w==i)
  if not len(ids):continue
  # Endpoint ownership only when actual historical original pose bytes
  # agree with original rigid transform to <0.001 mm. Numerical F32
  # representation diagnostic; not a new attachment or medical claim.
  okay=np.ones(len(ids),bool);deltas=[];exactc=[]
  for a in angles:
   p0=poses[a];actual=read(R/p0['files'][k]['name'],'<f4',p0['files'][k]['sha']).reshape(-1,3)[ids];want=(tx(owner,x[ids],p0['meta']['bones'])*S).astype('<f4');e=np.linalg.norm(actual.astype(float)-want.astype(float),axis=1)/S;okay&=e<.001;deltas.append(float(e.max(initial=0)));exactc.append(int(np.all(actual==want,axis=1).sum()))
  checks.append({'id':k,'owner':owner,'rawInheritedEndpointCount':len(ids),'verifiedHistoricalRigidEndpointCount':int(okay.sum()),'excluded':int((~okay).sum()),'maxHistoricalEncodingErrorMm':max(deltas),'exactF32SamplesPerPose':exactc,'weightsSHA':s['files']['weights']['sha']})
  addgroup(k+'/coarse/'+owner,k,owner,x[ids[okay]],ids[okay],'coarseVirtual',p['weights']['sha'])
r=json.load(open(T/'trap-compare-manifest.json'));x=read(T/'trap-rest-mm.f64','<f8',r['sourceRestSHA']).reshape(-1,3);c=read(T/'trap-owner.u8','u1',r['classesSHA']);assert len(x)==len(c)
for i,owner in [(1,'trunk'),(2,'clavicle')]:
 ids=np.flatnonzero(c==i);addgroup('v59TrapUpper/raw/'+owner,'v59TrapUpper',owner,x[ids],ids,'raw',r['classesSHA'])
for P in [N,D/'deltoid-raw']:
 for r in json.load(open(P/'receipt.json'))['rows']:
  k=r['id'];assert r['sourceExact']and r['materialOK'];s,_,w=sourceByK[k];x=read(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;p=read(P/f'{k}-parent.bin','<u4');assert len(x)==len(p)==r['exactVertices'] and p.max()<len(w)
  for i,owner in enumerate(specs[k]):
   ids=np.flatnonzero(w[p]==i);addgroup(k+'/raw/'+owner,k,owner,x[ids],ids,'raw',H(w.tobytes())+':'+H(p.tobytes()))
X=np.concatenate(arrays);owners=np.asarray(ownerIds,int);labels=np.concatenate(labels);G=len(groups);print('groups',G,'points',len(X),'raw',sum(x['pointCount']for x in groups if x['sourceKind']=='raw'),flush=True)
# Existing archive-based rig variants; compare current measured stock
# rotations with previous research receipt before applying its recorded
# rotation or alternate source articular offset.
def gap_and_shift(b,base):
 AC=np.array(b['scapula']['rest'])/S;GH=np.array(b['humerus']['rest'])/S
 return {'SCMarkerShiftMm':float(np.linalg.norm(np.array(b['clavicle']['p'])-base['clavicle']['p'])/S),'oldACMarkerGapMm':float(np.linalg.norm(tx('clavicle',AC,b)-np.array(b['scapula']['p'])/S)),'oldGHMarkerGapMm':float(np.linalg.norm(tx('scapula',GH,b)-np.array(b['humerus']['p'])/S)),'clavicleRotationDeltaDeg':float((Rot.from_quat(b['clavicle']['q'])*Rot.from_quat(base['clavicle']['q']).inv()).magnitude()*180/np.pi),'scapulaRotationDeltaDeg':float((Rot.from_quat(b['scapula']['q'])*Rot.from_quat(base['scapula']['q']).inv()).magnitude()*180/np.pi),'GHShiftMm':float(np.linalg.norm(np.array(b['humerus']['p'])-base['humerus']['p'])/S),'humerusOrientationDeltaDeg':float((Rot.from_quat(b['humerus']['q'])*Rot.from_quat(base['humerus']['q']).inv()).magnitude()*180/np.pi)}
law=json.load(open(Q/'ac-spline-law0730.json'));spline=PchipInterpolator(law['anglesDeg'],law['normalMm']);n=np.array(json.load(open(Q/'ac-patch0730.json'))['clavicle']['planeAxes'][2]);n/=np.linalg.norm(n)
pv=json.load(open(Q/'ac-common-pivot0730.json'));pivot=np.array(pv['pivotOffsetMm']);coupled=json.load(open(Q/'ac-coupled0730.json'));coup={x['angle']:x for x in coupled if x['plane']==90}
rigs={}
for a in angles:
 base=poses[a]['meta']['bones'];rigs[a]={'stock':copy.deepcopy(base)}
 C=Rot.from_quat(base['clavicle']['q']);Sc=Rot.from_quat(base['scapula']['q']);rel=C.inv()*Sc
 for name,t in [('sourceNormalSpline',n*float(spline(a))),('sourcePatchPivot',(np.eye(3)-rel.as_matrix())@pivot)]:
  d=C.apply(t)*S;v=copy.deepcopy(base)
  for k in ['scapula','humerus']:v[k]['p']=(np.array(v[k]['p'])+d).tolist()
  rigs[a][name]=v
 if a in [60,90,135,171]:
  c=coup[170 if a==171 else a];q=c['baseBones']
  for k in ['scapula','clavicle']:assert np.linalg.norm(np.array(q[k]['q'])-base[k]['q'])<1e-12 and np.linalg.norm(np.array(q[k]['p'])-base[k]['p'])<1e-12
  for v in c['variants']:
   b=copy.deepcopy(v['bones']);b['humerus']['q']=base['humerus']['q'];rigs[a]['fixedMarker-'+str(v['mode'])]=b
 allbase=rigs[a]['stock']
 for mode,b in rigs[a].items():print('rig',a,mode,gap_and_shift(b,allbase),flush=True)
# Build owner-point world transformations once; retain source material
# not any deformed free vertex. Static owner remains identical.
Y={}
for a in angles:
 for mode,b in rigs[a].items():
  y=X.copy()
  for name,code in ownerCode.items():
   if code:y[owners==code]=tx(name,X[owners==code],b)
  Y[(a,mode)]=y
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={r['id']:r for r in atlas['verified']};mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
summ={(a,mode):{'total':{'adverse':0,'newVsStock':0,'worseVsStock':0,'unresolved':0,'maxExtraMm':0.},'groups':{g['name']:{'adverse':0,'newVsStock':0,'worseVsStock':0,'unresolved':0,'maxExtraMm':0.}for g in groups},'boneRows':[]}for a in angles for mode in rigs[a]}
def mesh(fn):
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idx[fn[:-4]]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();b=rd.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(b.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(b),fn;return v,f
for bone,fn in bones.items():
 V,F=mesh(fn);lo=V.min(0);hi=V.max(0);bcode=ownerCode.get(bone,0)
 # Relative transforms are identical to source for points of the same
 # rigid owner (or trunk to static bone), so no newly adverse depth.
 relevant=owners!=bcode
 if not relevant.any():continue
 def inbbox(p):return relevant&np.all((p>=lo)&(p<=hi),axis=1)
 # Avoid building a BVH when no compared point can physically penetrate.
 q={key:(inv(bone,Y0,rigs[key[0]][key[1]])if bone in ownerCode and bone!='trunk'else Y0)for key,Y0 in Y.items()}
 if not any(inbbox(v).any()for v in q.values()):continue
 with nd.Mesh(V,F)as m:
  def dep(p):
   ids=np.flatnonzero(inbbox(p));d=np.zeros(len(X));u=np.zeros(len(X),bool)
   if len(ids):
    ds,fs,bc,flag,wi=m.query(p[ids],threads=2);d[ids]=np.maximum(-ds,0);u[ids]=(flag!=0)&(np.abs(ds)>1e-6)
   return d,u
  d0,u0=dep(X)
  for a in angles:
   b0,bu=dep(q[(a,'stock')]);base=b0-d0
   for mode in rigs[a]:
    d,u=(b0,bu)if mode=='stock'else dep(q[(a,mode)]);v=d-d0;bad=v>.1;new=bad&(base<=.1);worse=v>np.maximum(base,.1)+1e-6;unc=u|u0
    if not (bad|unc|worse).any():continue
    agg=summ[(a,mode)];bm=[]
    for j in np.unique(labels[bad|unc|worse]):
     sel=labels==j;rec={'group':groups[j]['name'],'adverse':int((sel&bad).sum()),'newVsStock':int((sel&new).sum()),'worseVsStock':int((sel&worse).sum()),'unresolved':int((sel&unc).sum()),'maxExtraMm':float(v[sel].max(initial=0))};bm.append(rec)
     for c in (agg['total'],agg['groups'][groups[j]['name']]):
      for k in ['adverse','newVsStock','worseVsStock','unresolved']:c[k]+=rec[k]
      c['maxExtraMm']=max(c['maxExtraMm'],rec['maxExtraMm'])
    agg['boneRows'].append({'bone':bone,'rows':bm})
 print('bone done',bone,'sec',round(time.time()-ts),flush=True)
rows=[]
for a in angles:
 for mode,b in rigs[a].items():
  q={'angle':a,'mode':mode,'markers':gap_and_shift(b,rigs[a]['stock']),'bones':b,**summ[(a,mode)]};rows.append(q);print('RESULT',a,mode,q['total'],q['groups'].get('v59TrapMiddle/raw/scapula'),flush=True)
out={'scope':__doc__,'angles':angles,'sourceStockEndpointChecks':checks,'groups':groups,'pointCount':len(X),'boneCount':len(bones),'rows':rows,'priorLawSHA':H((Q/'ac-spline-law0730.json').read_bytes()),'priorPivotSHA':H((Q/'ac-common-pivot0730.json').read_bytes()),'priorCoupledSHA':H((Q/'ac-coupled0730.json').read_bytes()),'seconds':time.time()-ts,'releaseReady':False}
(D/'owner-rig-compare1500.json').write_text(json.dumps(out,indent=2))
