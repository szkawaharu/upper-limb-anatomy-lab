"""Original source-index vertex-only bone signed-depth comparison at
measured 135°, independent exact material/mono receipt. No claim about
source-conforming triangles or reciprocal bone contacts. Point-cloud
distance upper bound to actual source-related humerus gap witness."""
from pathlib import Path
import sys,json,hashlib,re,numpy as np,importlib.util,vtk
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
from vtk.util.numpy_support import vtk_to_numpy
H=lambda a:hashlib.sha256(a).hexdigest();S=.00555
A,B,O=map(Path,sys.argv[1:]);O.mkdir(exist_ok=True,parents=True)
def load(p):
 z=np.load(p);r=json.load(open(p.with_suffix('.json')));a=json.load(open(p.with_name(p.stem+'-exact-material.json')));b=json.load(open(p.with_name(p.stem+'-exact-monotone.json')));assert a['allPassed']and b['allPassed']and a['fieldSHA']==b['fieldSHA']==r['fieldSHA'];assert H(z['position'].tobytes())==r['positionSHA'];return z,r
a,ra=load(A);b,rb=load(B);assert np.array_equal(a['sourceIndices'],b['sourceIndices'])and ra['mode']==rb['mode']=='slide'
sp=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(sp);sp.loader.exec_module(g);I=a['sourceIndices'];X=g.X[I];V=a['position'].astype(float)/S;W=b['position'].astype(float)/S;c=int(ra['group']);groups=ra.get('sourceGroups',[c]);assert c==rb['group'] and groups==rb.get('sourceGroups',[c])
ndspec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(ndspec);ndspec.loader.exec_module(nd)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={x['id']:x for x in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({q['id']:q['file']for q in mm});assert len(bones)==82
rig=g.rigs[135];rows=[]
for bone,fn in bones.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ix[p.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4')
 rr=rig.get(bone);rot=Rotation.from_quat(rr['q'])if rr else Rotation.identity();bp=np.asarray(rr['p'])/S if rr else np.zeros(3);br=np.asarray(rr['rest'])/S if rr else np.zeros(3);y=rot.inv().apply(V-bp)+br;z=rot.inv().apply(W-bp)+br
 lo=v.min(0)-1;hi=v.max(0)+1;sel=np.flatnonzero(((y>=lo)&(y<=hi)).all(1)|((z>=lo)&(z<=hi)).all(1))
 if not len(sel):continue
 with nd.Mesh(v,f)as M:
  ds,_,_,fs,_=M.query(X[sel],threads=2);da,_,_,fa,_=M.query(y[sel],threads=2);db,_,_,fb,_=M.query(z[sel],threads=2)
 reserve=np.maximum(-ds,0)
 def summary(d,fl):
  extra=np.maximum(-d,0)-reserve;unc=((fs!=0)&(abs(ds)>1e-6))|((fl!=0)&(abs(d)>1e-6));return dict(points=len(d),adverse=int((extra>.1+1e-6).sum()),maxAddedDepthMm=float(extra.max(initial=0)),uncertain=int(unc.sum()))
 q=dict(bone=bone,before=summary(da,fa),after=summary(db,fb));rows.append(q);print(q,flush=True)
ws=json.load(open('research/20270101-0630/lat-common-owner-gap-bound0630.json'))['rows'];w=[q for q in ws if g.grp[q['commonHumeralPin']] in groups];r=rig['humerus'];rr=Rotation.from_quat(r['q']);br=np.array(r['rest'])/S;bp=np.array(r['p'])/S;pts=rr.apply(np.array([q['sourceBonePoint']for q in w])-br)+bp
da,_=cKDTree(V).query(pts);db,_=cKDTree(W).query(pts);bound=np.array([q['conditionalPinUpperBoundMm']for q in w]);stock=np.array([q['actualStockDistanceMm']for q in w]);assert np.all(da<=bound+3e-5)and np.all(db<=bound+3e-5)
wq=dict(count=len(w),actualStockMedian=float(np.median(stock)),beforePointCloudDistanceUpperBoundMedian=float(np.median(da)),afterPointCloudDistanceUpperBoundMedian=float(np.median(db)),beforeReductionMedianLowerBound=float(np.median(stock-da)),afterReductionMedianLowerBound=float(np.median(stock-db)),releaseReady=False)
q=dict(scope=__doc__,group=c,sourceGroups=groups,mode=ra['mode'],beforeFieldSHA=ra['fieldSHA'],afterFieldSHA=rb['fieldSHA'],angle=135,rows=rows,totals={m:{k:sum(x[m][k]for x in rows)for k in ['points','adverse','uncertain']}|dict(maxAddedDepthMm=max(x[m]['maxAddedDepthMm']for x in rows))for m in ['before','after']},humeralWitness=wq,releaseReady=False);(O/'same-slide-original-compare0730.json').write_text(json.dumps(q,indent=2));print(q['totals'],wq)
