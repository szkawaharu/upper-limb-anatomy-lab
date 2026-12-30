"""Group-trajectory transport comparison. Read all three primary Fig5-D
curves, construct relative Y-X-Y humeral orientation. Transport its superior
axis to the actual model's unchanged humeral shaft; isolate only residual
axial twist. A neutral calibration preserves the original source neutral.
No manual command override or clinical validation; research alternatives."""
from pathlib import Path
import importlib.util
sp=importlib.util.spec_from_file_location('fr','work0800/gh-frame0800.py');f=importlib.util.module_from_spec(sp);sp.loader.exec_module(f)
import numpy as np,json
from scipy.spatial.transform import Rotation as R
from scipy.interpolate import PchipInterpolator
O=f.O;P=json.load(open(O/'gh-paper-full0800.json'));G=json.load(open('work0730/results/rig-dense0730.json'));N=f.N;norm=f.norm;y=f.y
keys=['abduction','scapular','flexion'];names=['plane','elevation','axial'];spl={}
for panel in names:
 for k in keys:
  z=P['panels'][panel][k];points=[(0.,P['neutralTableI'][panel])]+[(r['elev'],r['valueDeg'])for r in z['samples']if r['valueDeg'] is not None]+[(z['endpoint']['elev'],z['endpoint']['valueDeg'])]
  # Paper mean endpoint at varying e is approximate; plateau beyond it.
  spl[panel,k]=PchipInterpolator([r[0]for r in points],[r[1]for r in points],extrapolate=False)
def smooth(u):u=np.clip(u,0.,1.);return u*u*(3-2*u)
def group(e,p):
 j=0 if p<=40 else 1;u=p/40 if p<=40 else (p-40)/50;w=smooth(u);out=[]
 for n in names:
  a,b=spl[n,keys[j]],spl[n,keys[j+1]]
  out.append(float((1-w)*a(min(e,float(a.x[-1])))+w*b(min(e,float(b.x[-1])))))
 return R.from_euler('YXY',out,degrees=True),out
def swing(u,v):
 d=float(np.dot(u,v));c=np.cross(u,v)
 if d<-.999999999:raise ValueError('antipodal source/group shaft')
 return R.from_quat(np.r_[c,1+d])
def angle_y(M):
 m=M.as_matrix();return np.rad2deg(np.arctan2(m[0,2],m[2,2]))
def diff(e,p,b,landmark='AC'):
 S=R.from_quat(b['scapula']['q'])*f.Sfs[landmark];H=R.from_quat(b['humerus']['q'])*f.Hf;rel=S.inv()*H;g,angles=group(e,p);u=g.apply(y);v=rel.apply(y);ang=np.rad2deg(np.arccos(np.clip(u@v,-1,1)))
 target=swing(u,v)*g;tw=rel.inv()*target;assert N(tw.apply(y)-y)<1e-9
 return float(angle_y(tw)),float(ang),angles,rel,target
out=[]
for p in range(0,91,10):
 rows=[r for r in G['rows']if r['plane']==p];assert len(rows)==73
 for landmark in ['AC','AA']:
  d=[diff(r['angle'],p,r['bones'],landmark)for r in rows]
  phase=np.rad2deg(np.unwrap(np.deg2rad([z[0]for z in d])));d0=phase[0]
  for r,q,t in zip(rows,d,phase):
   e=r['angle'];b=r['bones'];H=R.from_quat(b['humerus']['q'])
   # Candidate absolute transport (smoothly introduced, not neutral at e>0) and
   # neutral-calibrated full/half changes. Manual axial remains a separate
   # additive rotation about the same source shaft.
   offsets={'transportAbsolute':-float(t)*smooth(e/30),'transportNeutral':-float(t-d0),'transportHalf':-.5*float(t-d0)}
   # Reference at elevation 60 for source-relative change, fade in 60->90.
   i60=next(i for i,x in enumerate(rows)if x['angle']==60);offsets['transportRelative60']=-float(t-phase[i60])*smooth((e-60)/30)
   for mode,ax in offsets.items():
    Hr=H*R.from_rotvec(f.shaft*np.deg2rad(ax));bones=json.loads(json.dumps(b));bones['humerus']['q']=Hr.as_quat().tolist()
    out.append({'angle':e,'plane':p,'landmark':landmark,'mode':mode,'offsetDeg':ax,'rawTargetTwistDeg':float(t),'neutralTwistDeg':float(d0),'groupShaftMismatchDeg':q[1],'groupAngles':q[2],'shaftError':float(N(H.apply(f.shaft)-Hr.apply(f.shaft))),'baseBones':b,'bones':bones})
   if p in [0,20,40,90]and e in [0,15,30,60,90,120,135,180]and landmark=='AC':
    print(p,e,'target',round(float(t),2),'neutral offset',round(float(d0),2),'shaft mismatch',round(q[1],2),'candidates',[(k,round(v,2))for k,v in offsets.items()],flush=True)
(O/'gh-transport-dense0800.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},separators=(',',':')))
