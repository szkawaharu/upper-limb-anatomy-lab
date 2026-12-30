"""Baseline-oriented contact halfspaces for source-metric ADMM.
Nearest bone/muscle constraints permit tangential motion rather than
isotropic freeze. Exact newly crossing triangle pairs get a common
prior separating plane, preserving pair identity; shared-feature risks
are temporarily frozen at prior pose, not anatomical attachments.
This is a numeric solver proposal, not acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,re,sys,time,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');OUT=Path('../../work0900/results');P=Path('/tmp/native-lat-field0200');S=.00555;s=S;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();AT=Path('/tmp/atlas0530')
m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load('../results/serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;G=q['faces'].astype(int);B=q['positionsF32'];nlat=len(L);orig=np.r_[L,B];z=np.load(D/'localarap-risk-revert-40800.npz');raw=orig.copy();raw[z['index']]=z['position'];cur=raw.astype(float)/S;labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];lab=np.r_[labels,np.full(len(B),10)];ff=np.r_[F,G+nlat];parts={str(k):ff[(lab[ff]==k).all(1)]for k in np.unique(lab)}
part=int(sys.argv[1])if len(sys.argv)>1 else 7
I=np.flatnonzero(lab==part);partf=parts[str(part)];mov=np.zeros(len(cur),bool);mov[I]=True;rows=[];hold=set();meta=[]
def add(ids,n,b,kind):
 a=np.asarray(ids,int).ravel();n=np.asarray(n,float).reshape(-1,3);b=np.asarray(b,float).ravel();assert len(a)==len(n)==len(b) and np.isfinite(n).all()and np.isfinite(b).all();sel=mov[a]&(N(n)>.5)
 # Normalized inequalities n·(x−baseline)>=b.
 rows.extend((int(i),nn.tolist(),float(min(v,0)),kind)for i,nn,v in zip(a[sel],n[sel],b[sel]))
def poly(v,f):
 p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));p.SetPoints(pts);cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtk(np.arange(0,3*(len(f)+1),3,dtype=np.int64),deep=True),numpy_to_vtk(np.ascontiguousarray(f,dtype=np.int64).ravel(),deep=True));p.SetPolys(cells);return p
def cp_constraints(v,f,ids,kind,signed=False,frac=.5):
 if not len(ids):return
 p=poly(v,f);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator();sd=vtk.vtkImplicitPolyDataDistance();sd.SetInput(p);delta=[];dist=[];sg=[]
 for j in ids:
  c=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);d2=vtk.reference(0.);loc.FindClosestPoint(cur[j],c,cell,sub,d2);d0=cur[j]-np.array(c);l=float(np.sqrt(float(d2)));delta.append(d0);dist.append(l);sg.append(sd.EvaluateFunction(cur[j])if signed else l)
 delta=np.asarray(delta);dist=np.asarray(dist);sg=np.asarray(sg);amb=dist<1e-6;hold.update(ids[amb].tolist());n=delta/np.maximum(N(delta)[:,None],1e-30)
 if signed:n*=np.where(sg<0,-1,1)[:,None] # outward, even if originally inside
 add(ids,n,-frac*np.maximum(sg,0),kind);meta.append({'kind':kind,'vertices':len(ids),'ambiguous':int(amb.sum()),'distanceMin':float(dist.min()),'distanceMax':float(dist.max())})
# Regenerate exact obstacle geometry matching prior clearance indices.
S0=Path('/tmp/stock-native0700');rr=json.load(open(S0/'receipt.json'));assert rr['allPassed'] and len(rr['source'])==17;pose=next(x for x in rr['poses']if x['angle']==87)
def get(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
stock={r['id']:(get(S0,pose['files'][r['id']],'<f4').astype(float)/S,get(S0/'reference',r['files']['faces'],'<u4'))for r in rr['source']}
tr=np.load('../../work0730/results/trap87-corrected0730.npz');assert H(tr['position'].tobytes())=='e86b3c2680a03d8dd1de46da3924f89756bc7144c39579d58ea7e33fb21ac70c'
obstacles={'native-'+k:(cur,f)for k,f in parts.items()};obstacles.update(stock);obstacles['correctedTrap']=(tr['position'].astype(float)/S,tr['faces'])
clear=np.load(O/'root-clearance0830.npz');obs=clear['obstacleNames'];nearest=clear['nearest'];other=clear['other'];bo=clear['boneNames'];bn=clear['boneNearest'];bd=clear['bone'];nearLimit=8.
for j,k in enumerate(obs):
 ids=I[(nearest[I]==j)&(other[I]<nearLimit)];v,f=obstacles[str(k)];cp_constraints(v,f,ids,'near-muscle-'+str(k),frac=.55)
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};assert atlas['allPassed'];bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones.update({r['id']:r['file']for r in man});assert list(bones)==list(bo)
rig=json.load(open('../results/rig-stock86-87.json'))['87'];identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
def bone_mesh(name):
 fn=bones[name];data=(AT/fn).read_bytes();rr0=ids0[fn[:-4]];assert H(data)==rr0['sha256'] and hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==rr0['gitBlobSha1'];num=int(np.frombuffer(data,'<u4',count=1,offset=80)[0]);dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);v=np.frombuffer(data,dt,count=num,offset=84)['v'].reshape(-1,3).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];r=rig.get(name,identity);v=Rotation.from_quat(r['q']).apply(v-np.asarray(r['rest'])/S)+np.asarray(r['p'])/S;f=np.arange(len(v),dtype=np.uint32).reshape(-1,3);return v,f
for j,name in enumerate(bo):
 ids=I[(bn[I]==j)&(bd[I]<nearLimit)]
 if len(ids):cp_constraints(*bone_mesh(str(name)),ids,'near-bone-'+str(name),signed=True,frac=.55)
print('nearest constraints',len(rows),'ambiguous holds',len(hold),flush=True)
# Prior separating plane for actual newly crossed triangle pair. Both
# moving triangles can slide tangential to the plane, retaining old separation.
def axis(a,b):
 ea=a[[1,2,0]]-a;eb=b[[1,2,0]]-b;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);ax=np.r_[na[None],nb[None],np.cross(ea[:,None],eb[None,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)];ln=N(ax);ax=ax[ln>1e-12]/ln[ln>1e-12,None]
 if not len(ax):return None
 pa=a@ax.T;pb=b@ax.T;g1=pa.min(0)-pb.max(0);g2=pb.min(0)-pa.max(0);k=int(np.argmax(np.r_[g1,g2]));return (ax[k],float(g1[k]),float(pb[:,k].max()),float(pa[:,k].min()))if k<len(ax)else (-ax[k-len(ax)],float(g2[k-len(ax)]),float(-pb[:,k-len(ax)].min()),float(-pa[:,k-len(ax)].max()))
def pair(aid,bid,a,b,kind):
 z=axis(a,b);aa=np.asarray(aid,int);bb=np.asarray(bid,int);ha=aa>=0;hb=bb>=0
 if z is None or z[1]<=1e-7:
  hold.update(aa[ha&mov[np.maximum(aa,0)]].tolist());hold.update(bb[hb&mov[np.maximum(bb,0)]].tolist());return
 n,g,lo,hi=z;mid=(lo+hi)/2;gap=min(g*.2,.0005)
 # if other side is fully stationary, a less restrictive plane near the
 # stationary surface leaves the original most material movement.
 ma=ha&mov[np.maximum(aa,0)];mb=hb&mov[np.maximum(bb,0)]
 if ma.any() and not mb.any():mid=lo+gap
 elif mb.any() and not ma.any():mid=hi-gap
 if ma.any():add(aa[ma],np.broadcast_to(n,(ma.sum(),3)),mid+gap-a[ma]@n,kind)
 if mb.any():add(bb[mb],np.broadcast_to(-n,(mb.sum(),3)),b[mb]@n-mid+gap,kind)
def read_json(p):return json.load(open(p))
for tag in sys.argv[2:]:
 path=OUT/(tag+'-contact0900.json')
 if path.exists():j=read_json(path)
 elif (OUT/'material-contact0900.json').exists() and read_json(OUT/'material-contact0900.json')['rows'][0]['file']==tag+'.npz':j=read_json(OUT/'material-contact0900.json')
 else:raise FileNotFoundError(path)
 before=len(rows)
 for r in j['rows']:
  if r['file']!=tag+'.npz':continue
  for i,k in r['addedPairs']:a=F[i];b=G[k]+nlat;pair(a,b,cur[a],cur[b],'native-pair')
 for r in read_json(OUT/(tag+'-stock-neighbors0730.json'))['rows']:
  v,f=stock[r['muscle']]
  for i,k in r['addedPairs']:a=ff[i];b=f[k];pair(a,np.full(3,-1),cur[a],v[b],'stock-'+r['muscle'])
 for r in read_json(OUT/(tag+'-self-sheet0730.json'))['rows']:
  if 'part'in r:
   f=parts[r['part']]
   for i,k in r['nonadjacent']['addedPairs']:a=f[i];b=f[k];pair(a,b,cur[a],cur[b],'self-'+r['part'])
   for i,k in r['shared']['addedPairs']:hold.update(np.r_[f[i],f[k]].tolist())
  else:
   f,g=[parts[x]for x in r['pair']]
   for i,k in r['addedPairs']:a=f[i];b=g[k];pair(a,b,cur[a],cur[b],'internal-'+str(r['pair']))
 # For actual bone-failure faces get nearest signed directions to implicated
 # bone, not additional anatomical attachments. Exact triangle proof required.
 for r in read_json(OUT/(tag+'-bone0730.json'))['rows']:
  riskFaceIDs=set()
  for k in ['restRelative','priorPoseRelative']:riskFaceIDs.update(r[k].get('violationIDs',[])+r[k].get('unresolvedIDs',[]))
  if riskFaceIDs:
   ids=np.unique(ff[list(riskFaceIDs)]);ids=ids[mov[ids]];cp_constraints(*bone_mesh(r['bone']),ids,'risk-bone-'+r['bone'],signed=True,frac=.20)
 print('exact candidate constraints',tag,len(rows)-before,'holds',len(hold),flush=True)
# Keep each original constraint. Deduplicate near-identical numerical normals
# only if exact float normals coincide (no quantization of direction).
uniq={}
for i,n,b,k in rows:
 key=(i,*n)
 if key not in uniq or b>uniq[key][0]:uniq[key]=(b,k)
ids=np.array([k[0]for k in uniq],int);normal=np.array([k[1:]for k in uniq],float);bound=np.array([v[0]for v in uniq.values()]);hold=np.array(sorted(set(hold)&set(I.tolist())),int);assert (bound<=0).all();np.savez_compressed(OUT/f'material-constraints-{part}0900.npz',index=ids,normal=normal,bound=bound,hold=hold)
rr={'scope':__doc__,'part':part,'constraints':len(ids),'constrainedVertices':len(np.unique(ids)),'holdVertices':len(hold),'maxPerVertex':int(np.bincount(ids,minlength=len(cur)).max()),'kinds':{k:sum(1 for v in uniq.values()if v[1]==k)for k in set(v[1]for v in uniq.values())},'nearestRows':meta,'releaseReady':False};print(json.dumps({k:v for k,v in rr.items()if k!='nearestRows'},indent=2));(OUT/f'material-constraints-{part}0900.json').write_text(json.dumps(rr,indent=2))
