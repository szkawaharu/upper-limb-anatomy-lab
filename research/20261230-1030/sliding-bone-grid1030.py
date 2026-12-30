"""Sampled SDF for curved bone contact projection; exact triangle guard
remains independent. Grid is an optimization oracle, not evidence."""
from pathlib import Path
import numpy as np,json,hashlib,sys,re,vtk,time
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
R=Path('research');OUT=Path('../../work1030/results');AT=Path('/tmp/atlas0530');S=s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);P=Path('/tmp/native-lat-field0200')
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};assert atlas['allPassed']
bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
rig=json.load(open('../results/rig-stock86-87.json'))['87']
def sd(b,q):
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(q));b.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(q),deep=False),u);return vtk_to_numpy(u).copy()
name=sys.argv[1];step=float(sys.argv[2]);fn={'scapula':'FMA13395.stl','humerus':'FMA23130.stl'}[name];data=(AT/fn).read_bytes();assert H(data)==ids0[fn[:-4]]['sha256'];b=Bone(fn,rig[name])
lo=np.floor((b.lo-5)/step)*step;hi=np.ceil((b.hi+5)/step)*step;axes=[np.arange(a,z+step/2,step)for a,z in zip(lo,hi)];shape=tuple(len(x)for x in axes);out=np.empty(shape,np.float32)
start=time.monotonic()
for a,x in enumerate(axes[0]):
 g=np.stack(np.meshgrid([x],axes[1],axes[2],indexing='ij'),-1).reshape(-1,3);out[a]=sd(b,g).reshape(shape[1:]); 
 if a%16==0:print(name,a,len(axes[0]),time.monotonic()-start,flush=True)
p=OUT/f'sliding-grid-{name}-{step:g}1030.npz';np.savez_compressed(p,grid=out,origin=lo,step=step,rigq=rig[name]['q'],rigp=rig[name]['p'],rigr=rig[name]['rest'])
rng=np.random.default_rng(411);v=rng.uniform(lo,hi,(4000,3));from scipy.ndimage import map_coordinates
actual=sd(b,v);pred=map_coordinates(out,((v-lo)/step).T,order=1);err=np.abs(actual-pred);row={'bone':name,'shape':shape,'stepMm':step,'sha':H(p.read_bytes()),'sourceSHA':H(data),'absErrorQuantileMm':np.quantile(err,[0,.5,.95,.99,1]).tolist(),'nearSurfaceMaxMm':float(err[abs(actual)<3].max(initial=0)),'releaseReady':False};(p.with_suffix('.json')).write_text(json.dumps(row,indent=2));print(row,flush=True)
