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
np.savez_compressed(OUT/f'neutral-humerus-distance-{mode}1100.npz',sourceSigned=a0,priorSigned=d0,sourceSHA=H(rd('sourceFloat32').tobytes()),candidateSHA=H(src.read_bytes()))
rows=[]
for rad in [30.,45.]:
 # d<=2mm moves almost rigid, smoothly fades over broader region.
 t=np.clip((rad-np.maximum(a0,0))/(rad-2),0,1);w=t*t*(3-2*t);w[pin]=0;v=v0+(h-v0)*w[:,None];v[pin]=p0;raw1=(v*S).astype('<f4');assert np.array_equal(raw1[seamA],raw1[seamB])and np.array_equal(raw1[pin],raw0[pin])
 z=raw1.astype(float)/S;d1=evalD(b0,z,True);dif1=np.maximum(-d1,0)-np.maximum(-a0,0);m0=measures(z[I]);p=OUT/f'low-humerus-all-{mode}-{rad:g}-1100.f32';p.write_bytes(raw1.tobytes());row={'radiusMm':rad,'boneVerticesAdditional':int((dif1>.1).sum()),'maxAdditionalMm':float(dif1.max(initial=0)),'shape':m0,'maxCorrectionMm':float(N(z-v0).max()),'affected':int((w>0).sum()),'sha':H(raw1.tobytes())};rows.append(row);print(row,flush=True)
(D if False else OUT/f'neutral-humerus-all-{mode}1100.json').write_text(json.dumps({'scope':__doc__,'sourceSHA':H(src.read_bytes()),'before':{'boneVerticesAdditional':int(bad.sum()),'maxAdditionalMm':float(dif.max())},'rows':rows,'releaseReady':False},indent=2))
