"""Independent dense actual pose field sampled signed-distance check of
source-normal spline; not a continuous exact contact certificate."""
import importlib.util
sp=importlib.util.spec_from_file_location('s','work0730/ac-source0730.py');z=importlib.util.module_from_spec(sp);sp.loader.exec_module(z)
import numpy as np,json,sys
from scipy.spatial.transform import Rotation as R
from scipy.interpolate import PchipInterpolator
O=z.O;N=lambda x:np.linalg.norm(x,axis=-1);ds={k:z.part(k)for k in ['scapula','clavicle']};grid=json.loads((O/'rig-dense0730.json').read_text())['rows'];law=json.load(open(O/'ac-spline-law0730.json'));spl=PchipInterpolator(law['anglesDeg'],law['normalMm']);patch=json.loads((O/'ac-patch0730.json').read_text());n=np.array(patch['clavicle']['planeAxes'][2]);n/=N(n)
sets=[]
for k,l in [('scapula','clavicle'),('clavicle','scapula')]:
 X,F,E,_,_=ds[k];x=z.samples(X,F,E);x=x[N(x)<35];di=ds[l][-1];src=z.dist(di,x);m=src<12;sets.append((k,l,x[m],src[m],di))
def calc(r,t):
 out=[]
 for k,l,x,src,di in sets:
  xx=r.apply(x)+t if k=='scapula' else r.inv().apply(x-t)
  X=ds[l][0];lb=N(np.maximum(np.maximum(X.min(0)-xx,xx-X.max(0)),0));m=lb<.2;d=lb.copy();d[m]=z.dist(di,xx[m]);out.append((d,src))
 return out
plane=int(sys.argv[1]);rows=[]
for a in grid:
 if a['plane']!=plane:continue
 e=a['angle'];r=z.rel(a['bones']);t=n*float(spl(e));d=calc(r,t)
 C=R.from_quat(a['bones']['clavicle']['q']);delta=C.apply(t)*z.S;b=json.loads(json.dumps(a['bones']));b['scapula']['p']=(np.array(b['scapula']['p'])+delta).tolist();b['humerus']['p']=(np.array(b['humerus']['p'])+delta).tolist()
 row={'angle':e,'plane':plane,'minDistance':[float(q[0].min())for q in d],'relativeMaxExtra':[float((np.maximum(-q[0],0)-np.maximum(-q[1],0)).max(initial=0))for q in d],'penetrationSamples':[int((q[0]<0).sum())for q in d],'oldAcMarkerDisconnectionMm':float(N(t)),'baseBones':a['bones'],'bones':b};rows.append(row);print(plane,e,row['minDistance'],row['relativeMaxExtra'],flush=True)
 (O/f'ac-spline-dense-p{plane}.json').write_text(json.dumps(rows,separators=(',',':')))
