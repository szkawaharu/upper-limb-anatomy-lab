"""Source-distance humeral transport prior at actual control neutral.
Smooth ambient interpolation, no new hard attachments. Preserve every
true model owner and shared source seam. Contacts and shape are diagnostic."""
from pathlib import Path
import numpy as np,json,hashlib,sys,vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
from scipy.spatial.transform import Rotation
exec(Path('../../work1100/results/neutral-continuation1100.py').read_text().split('mode=sys.argv[1]')[0])
AT=Path('/tmp/atlas0530');s=S;fn='FMA23130.stl';atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));row=next(z for z in atlas['verified']if z['id']=='FMA23130');assert H((AT/fn).read_bytes())==row['sha256'];bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
def sd(b,pts):
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(pts));b.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(pts),deep=False),u);return vtk_to_numpy(u).copy()
def evalD(b,z,pose):
 q=b.back(z)if pose else z;d=N(np.maximum(np.maximum(b.lo-q,q-b.hi),0));i=d<50;d[i]=sd(b,q[i]);return d
mode=sys.argv[1];src=OUT/sys.argv[2];ang=float(sys.argv[3]);raw0=np.fromfile(src,'<f4').reshape(-1,3);v0=raw0.astype(float)/S;sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);pin=pins[sel];p0=exact_pins(ang,sel);assert np.array_equal(raw0[pin],(p0*S).astype('<f4'))
r=rig[f'{ang:g}']['humerus'];rot=Rotation.from_quat(r['q']);h=rot.apply(X-np.array(r['rest'])/S)+np.array(r['p'])/S;b0=Bone(fn,r);a0=evalD(b0,X,False);d0=evalD(b0,v0,True)
dif=np.maximum(-d0,0)-np.maximum(-a0,0);bad=dif>.1;print('before humeral vertex additional',bad.sum(),dif.max(), 'source positive depth range for bad',np.quantile(a0[bad],[0,.25,.5,.95,1]).tolist(),flush=True)
# Exact rigid transform preserves original signed distance to humerus.
assert np.max(N(b0.back(h)-X))<1e-9
vv=np.fromfile(OUT/'low-humerus-fixed-45-1100.f32','<f4').reshape(-1,3).astype(float)/S
d1=evalD(b0,vv,True);dif1=np.maximum(-d1,0)-np.maximum(-a0,0);bad=np.flatnonzero(dif1>.1);print('remaining labels',np.unique(labels[bad],return_counts=True),'pin',np.isin(bad,pins).sum(),'active',active[bad].sum(),flush=True)
rows=[]
for k in np.unique(labels[bad]):
 ids=bad[labels[bad]==k];row={'part':int(k),'vertices':len(ids),'allSourcePartVertices':int((labels==k).sum()),'sourceDistanceRangeMm':np.quantile(a0[ids],[0,.5,1]).tolist(),'addedDepthRangeMm':np.quantile(dif1[ids],[0,.5,1]).tolist(),'ids':ids.tolist(),'fixedOwnerPoints':int(np.isin(ids,pins).sum())};rows.append(row);print(row,flush=True)
(OUT/'neutral-inactive-fragments1100.json').write_text(json.dumps({'scope':'Source fragments excluded from previous 4-sheet model; no anatomical owner inferred. Separate diagnostic only.','rows':rows,'releaseReady':False},indent=2))
