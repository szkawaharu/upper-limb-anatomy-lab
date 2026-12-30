"""Research-only alternate AC articulation: preserve every original rigid
rotation and source muscle attachment; separate paired surfaces along the
source local articular normal using smooth elevation-dependent displacement.
Old single-point AC connection is NOT satisfied; keep separate from fixed
model. Source geometry feasibility, not clinical translation measurement."""
import importlib.util
sp=importlib.util.spec_from_file_location('s','work0730/ac-source0730.py');z=importlib.util.module_from_spec(sp);sp.loader.exec_module(z)
import numpy as np,json
from scipy.spatial.transform import Rotation as R
O=z.O;N=lambda x:np.linalg.norm(x,axis=-1);ds={k:z.part(k)for k in ['scapula','clavicle']};grid=json.loads((O/'rig-grid0730.json').read_text())['rows'];patch=json.loads((O/'ac-patch0730.json').read_text());n=np.array(patch['clavicle']['planeAxes'][2]);n/=N(n)
sets=[]
for k,l in [('scapula','clavicle'),('clavicle','scapula')]:
 X,F,E,_,_=ds[k];x=z.samples(X,F,E);x=x[N(x)<35];di=ds[l][-1];src=z.dist(di,x);m=src<12;sets.append((k,l,x[m],src[m],di))
def calc(r,t):
 out=[]
 for k,l,x,src,di in sets:
  xx=r.apply(x)+t if k=='scapula' else r.inv().apply(x-t)
  X=ds[l][0];lb=N(np.maximum(np.maximum(X.min(0)-xx,xx-X.max(0)),0));m=lb<.2;d=lb.copy();d[m]=z.dist(di,xx[m]);out.append((d,src))
 return out
rows=[]
for a in grid:
 e=a['angle'];r=z.rel(a['bones'])
 # Analytic C1 plateau at 135 degrees; at 0 exactly identity. The magnitude
 # 2.65 is a geometric trial informed by 2.59mm worst sampled normal need,
 # NOT a value from patient data. No protected clinical claim.
 t=n*(2.65*np.sin(.5*np.pi*min(e/135,1)))
 d=calc(r,t)
 C=R.from_quat(a['bones']['clavicle']['q']);delta=C.apply(t)*z.S;b=json.loads(json.dumps(a['bones']));b['scapula']['p']=(np.array(b['scapula']['p'])+delta).tolist();b['humerus']['p']=(np.array(b['humerus']['p'])+delta).tolist()
 rows.append({'angle':e,'plane':a['plane'],'minDistance':[float(q[0].min())for q in d],'relativeMaxExtra':[float((np.maximum(-q[0],0)-np.maximum(-q[1],0)).max(initial=0))for q in d],'penetrationSamples':[int((q[0]<0).sum())for q in d],'oldAcMarkerDisconnectionMm':float(N(t)),'baseBones':a['bones'],'bones':b})
 if e%30==0: print(a['plane'],e,rows[-1]['minDistance'],rows[-1]['relativeMaxExtra'],N(t),flush=True)
 (O/'ac-articular-translation0730.json').write_text(json.dumps({'scope':__doc__,'normal':n.tolist(),'law':'2.65*sin(pi/2*min(elevation/135,1)) mm','rows':rows,'releaseReady':False},separators=(',',':')))
