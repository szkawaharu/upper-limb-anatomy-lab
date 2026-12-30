"""Contact-aware, separate sliding research variant: model owner points
do not become attachment to any new bone. Use exact posed obstacle mesh
normals and a conservative baseline halfspace. Vertex constraints are
not sufficient for triangle/continuous or anatomical acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,sys,re,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
exec(Path('../../work1000/results/sliding-variant1000.py').read_text().split('def solve_part(')[0])
OUT=Path('../../work1030/results');AT=Path('/tmp/atlas0530');s=S
bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};assert atlas['allPassed']
bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones.update({r['id']:r['file']for r in man});assert len(bones)==82
rig=json.load(open('../results/rig-stock86-87.json'))['87'];ident={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
def sd(b,q):
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(q));b.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(q),deep=False),u);return vtk_to_numpy(u).copy()
part=int(sys.argv[1]);q=np.load(OUT/'sliding-combined-first1000.npz');z=orig.copy();z[q['index']]=q['position'];proposal=z.astype(float)/S
I=np.flatnonzero((labs==part)&~fix);base=cur[I];dest=proposal[I];sweep=N(dest-base);out=[];meta=[]
for name,fn in bones.items():
 path=AT/fn;data=path.read_bytes();assert H(data)==ids0[fn[:-4]]['sha256']
 b=Bone(fn,rig.get(name,ident));pos=b.back(base);tpos=b.back(dest)
 # A conservative broad phase: candidate movement or initial close.
 dist=N(np.maximum(np.maximum(b.lo-pos,pos-b.hi),0))
 js=np.flatnonzero(dist<=sweep+6)
 if not len(js):continue
 ed=vtk.vtkFeatureEdges();ed.SetInputData(b.poly);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update()
 if ed.GetOutput().GetNumberOfCells()!=0:print('open bone',name,len(js),flush=True);continue
 d=sd(b,pos[js]);sel=(d<=sweep[js]+4);js=js[sel];d=d[sel]
 if not len(js):continue
 # Get exact signed distance gradient (normal pointing out of bone)
 # at the original fixed-pose point, not a fabricated attachment.
 g=b.grad(base[js]);l=N(g);ok=l>.9;js=js[ok];d=d[ok];g=g[ok]/l[ok,None]
 # Baseline is feasible. Positive clearance reserve for most points;
 # already inside source-level tolerances: don't increase penetration.
 bound=-.85*np.maximum(d,0)
 # Very far vertices may legitimately move around a convex obstacle,
 # halfspace acts conservatively in the baseline local neighborhood.
 out += [(int(i),n.tolist(),float(v),name) for i,n,v in zip(I[js],g,bound)]
 local_d=sd(b,tpos[js]);meta.append({'bone':name,'rows':len(js),'firstTrialInside':int((local_d<0).sum()),'firstTrialDeeper':int((np.maximum(-local_d,0)-np.maximum(-d,0)>.1).sum()),'baseInside':int((d<0).sum()),'firstTrialMin':float(local_d.min()),'minBefore':float(d.min())})
 print(name,meta[-1],flush=True)
# Keep prior source muscle separation directions for nearest 8mm region,
# regenerate at same baseline, split available clearance for jointly-moving
# two sheets. These are local contact planes, not attachment pins.
def poly(v,f):
 p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));p.SetPoints(pts);cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtk(np.arange(0,3*(len(f)+1),3,dtype=np.int64),deep=True),numpy_to_vtk(np.ascontiguousarray(f,dtype=np.int64).ravel(),deep=True));p.SetPolys(cells);return p
S0=Path('/tmp/stock-native0700');rr=json.load(open(S0/'receipt.json'));assert rr['allPassed'];pose=next(x for x in rr['poses']if x['angle']==87)
def get(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
stock={r['id']:(get(S0,pose['files'][r['id']],'<f4').astype(float)/S,get(S0/'reference',r['files']['faces'],'<u4'))for r in rr['source']}
tr=np.load('../../work0730/results/trap87-corrected0730.npz');assert H(tr['position'].tobytes())=='e86b3c2680a03d8dd1de46da3924f89756bc7144c39579d58ea7e33fb21ac70c'
parts={str(k):Ffull[(labs[Ffull]==k).all(1)]for k in np.unique(labs)}
obstacles={'native-'+k:(cur,f)for k,f in parts.items()};obstacles.update(stock);obstacles['correctedTrap']=(tr['position'].astype(float)/S,tr['faces'])
obstacles.pop('v59Lat',None);obstacles.pop('v58Serratus',None);obstacles.pop('v59TrapUpper',None)
clear=np.load(O/'root-clearance0830.npz');obs=clear['obstacleNames'];nearest=clear['nearest'];other=clear['other'];hold=[]
for j,k in enumerate(obs):
 k=str(k)
 if k not in obstacles or k==f'native-{part}':continue
 ids=I[(nearest[I]==j)&(other[I]<8)]
 if not len(ids):continue
 v,f=obstacles[k];p=poly(v,f);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator();ns=[];ds=[]
 for i in ids:
  c=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);d2=vtk.reference(0.);loc.FindClosestPoint(cur[i],c,cell,sub,d2);d0=cur[i]-np.array(c);l=N(d0);ns.append(d0/max(l,1e-30));ds.append(l)
 ns=np.array(ns);ds=np.array(ds);ok=ds>1e-5;hold.extend(ids[~ok].tolist());factor=.4 if k in ('native-7','native-8') else .65
 out.extend((int(i),n.tolist(),float(-factor*d),k)for i,n,d in zip(ids[ok],ns[ok],ds[ok]));print('muscle',k,len(ids),flush=True)
ix=np.array([r[0]for r in out],int);normal=np.array([r[1]for r in out],float);bound=np.array([r[2]for r in out]);assert (bound<=0).all()
np.savez_compressed(OUT/f'sliding-constraints-{part}1030.npz',index=ix,normal=normal,bound=bound,hold=np.array(hold,int));(OUT/f'sliding-constraints-{part}1030.json').write_text(json.dumps({'scope':__doc__,'rows':len(ix),'vertices':len(np.unique(ix)),'ambiguousHeldByExactCoincidence':len(set(hold)&set(ambiguous.tolist())),'boneRows':meta,'releaseReady':False},indent=2));print('DONE',part,len(ix),len(np.unique(ix)),len(hold),flush=True)
