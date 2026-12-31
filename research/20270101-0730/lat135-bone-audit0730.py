"""Paired exact-source component bone distance diagnostic at measured 135°.
Use identical conforming source vertex/edge/centroid samples in the
fixed and guarded sliding variants; retain original source penetration
reserve and 0.1 mm diagnostic threshold. Both forward and reciprocal
bone→component samples; not full LAT triangle collision/device acceptance."""
from pathlib import Path
import json,hashlib,numpy as np,sys,importlib.util,re,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
P,Q,O=map(Path,sys.argv[1:]);O.mkdir(exist_ok=True,parents=True)
def part(D):
 r=json.load(open(D/'receipt.json'))
 def read(k,t,h,dim):
  b=(D/(k+'.bin')).read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,dim)
 return r,read('source-mm','<f8','sourceMmSHA',3),read('decoded','<f8','decodedSHA',3)/S,read('faces','<u4','facesSHA',3),read('parents','<u4','globalParentsSHA',1).ravel()
r,X,A,F,pa=part(P);s,x,B,f,pb=part(Q);assert r['mode']=='fixed'and s['mode']=='slide'and r['group']==s['group']and np.array_equal(X,x)and np.array_equal(F,f)and np.array_equal(pa,pb)
assert not any(z[k]for z in [r,s]for k in ['edgeViolations','areaViolations'])and all(z['ownerFloat32Exact']for z in [r,s])
g=r['group'];groups=r.get('sourceGroups',[g]);assert groups==s.get('sourceGroups',[g]);ndspec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(ndspec);ndspec.loader.exec_module(nd)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={x['id']:x for x in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({q['id']:q['file']for q in mm});assert len(bones)==82
stock=json.load(open('/tmp/stock-broad0300/receipt.json'));rig=next(q['meta']['bones']for q in stock['poses']if q['angle']==135)
def samples(V,F):
 if not len(F):return np.empty((0,3))
 I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return np.vstack([V[I],V[E].mean(1),V[F].mean(1)])
p0,pA,pB=[samples(v,F)for v in [X,A,B]];lo=np.minimum(A.min(0),B.min(0))-1;hi=np.maximum(A.max(0),B.max(0))+1
def totals(ds,d,fs,fl):
 base=np.maximum(-ds,0);extra=np.maximum(-d,0)-base;unc=((fs!=0)&(abs(ds)>1e-6))|((fl!=0)&(abs(d)>1e-6))
 return dict(points=len(d),adverse=int((extra>.1+1e-6).sum()),uncertain=int(unc.sum()),maxAddedDepthMm=float(extra.max(initial=0)),maxPoseDepthMm=float(np.maximum(-d,0).max(initial=0)))

identity=dict(fixedField=r['fieldSHA'],slideField=s['fieldSHA'],source=r['sourceMmSHA'],faces=r['facesSHA'],fixedEncoded=r['decodedSHA'],slideEncoded=s['decodedSHA'],groups=groups,atlasReceipt=H(Path('research/20261231-0330/atlas-receipt0330.json').read_bytes()))
resume=O/'partial0730.json';rows=[];done=[]
if resume.exists():
 old=json.load(open(resume));assert old['identity']==identity;rows=old['rows'];done=old['bonesCompleted'];assert done==list(bones)[:len(done)] and all(row['bone'] in done for row in rows)

with nd.Mesh(X,F)as source,nd.Mesh(A,F)as ma,nd.Mesh(B,F)as mb:
 for bone,fn in bones.items():
  if bone in done:continue
  f0=Path('/tmp/atlas0530')/fn;assert H(f0.read_bytes())==ix[f0.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(f0));reader.Update();o=reader.GetOutput();assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
  v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];K=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4')
  rr=rig.get(bone);rot=Rotation.from_quat(rr['q'])if rr else Rotation.identity();bp=np.asarray(rr['p'])/S if rr else np.zeros(3);br=np.asarray(rr['rest'])/S if rr else np.zeros(3)
  qa=rot.inv().apply(pA-bp)+br;qb=rot.inv().apply(pB-bp)+br;lb=V.min(0)-1;hb=V.max(0)+1;sel=(((qa>=lb)&(qa<=hb)).all(1)|((qb>=lb)&(qb<=hb)).all(1))
  if sel.any():
   with nd.Mesh(V,K)as M:
    ds,_,_,fs,_=M.query(p0[sel],threads=2);da,_,_,fa,_=M.query(qa[sel],threads=2);db,_,_,fb,_=M.query(qb[sel],threads=2)
   row=dict(bone=bone,direction='componentToBone',fixed=totals(ds,da,fs,fa),slide=totals(ds,db,fs,fb));rows.append(row);print(row,flush=True)
  Z=rot.apply(V-br)+bp;I=np.flatnonzero(((Z[K].min(1)<=hi)&(Z[K].max(1)>=lo)).all(1));a=samples(V,K[I]);b=samples(Z,K[I]);sel=((b>=lo)&(b<=hi)).all(1)
  if sel.any():
   ds,_,_,fs,_=source.query(a[sel],threads=2);da,_,_,fa,_=ma.query(b[sel],threads=2);db,_,_,fb,_=mb.query(b[sel],threads=2)
   row=dict(bone=bone,direction='boneToComponent',fixed=totals(ds,da,fs,fa),slide=totals(ds,db,fs,fb));rows.append(row);print(row,flush=True)
  done.append(bone);tmp=resume.with_suffix('.tmp');tmp.write_text(json.dumps(dict(identity=identity,bonesCompleted=done,rows=rows),indent=2));tmp.replace(resume)
 # Actual source-linked humerus gaps whose nearest common owner is this component.
 witnesses=json.load(open('research/20270101-0630/lat-common-owner-gap-bound0630.json'))['rows'];labels=np.load('research/20261229-2330/native-lat-source2330.npz')['labels'];group=np.where(labels==9,0,labels)
 w=[q for q in witnesses if group[q['commonHumeralPin']] in groups];B0=np.array([q['expectedRigidPosedPin'] for q in w]);h=rig['humerus'];rr=Rotation.from_quat(h['q']);br=np.array(h['rest'])/S;bp=np.array(h['p'])/S;pts=rr.apply(np.array([q['sourceBonePoint'] for q in w])-br)+bp
 da,_,_,fa,_=ma.query(pts,threads=2);db,_,_,fb,_=mb.query(pts,threads=2);bound=np.array([q['conditionalPinUpperBoundMm']for q in w]);actual=np.array([q['actualStockDistanceMm']for q in w]);assert np.all(np.abs(da)<=bound+2e-5)and np.all(np.abs(db)<=bound+2e-5)
 witness=dict(count=len(w),actualStockMedian=float(np.median(actual)),conditionalUpperBoundMedian=float(np.median(bound)),fixedComponentMedian=float(np.median(np.abs(da))),slideComponentMedian=float(np.median(np.abs(db))),fixedUnsignedReductionMedian=float(np.median(actual-np.abs(da))),slideUnsignedReductionMedian=float(np.median(actual-np.abs(db))),fixedUncertain=int(((fa!=0)&(abs(da)>1e-6)).sum()),slideUncertain=int(((fb!=0)&(abs(db)>1e-6)).sum()),note='Only corresponding isolated original source component; not rendered coverage, not complete LAT body.')
q=dict(scope=__doc__,angle=135,group=g,sourceGroups=groups,rows=rows,bonesExamined=len(bones),totals={v:{k:sum(r[v][k]for r in rows)for k in ['points','adverse','uncertain']}|{'maxAddedDepthMm':max(r[v]['maxAddedDepthMm']for r in rows)}for v in ['fixed','slide']},humeralWitness=witness,releaseReady=False)
(O/'bone-witness-pair0700.json').write_text(json.dumps(q,indent=2));print(q['totals'],witness,flush=True)
