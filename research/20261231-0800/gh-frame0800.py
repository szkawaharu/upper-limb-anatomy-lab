"""Source-derived coordinate frames and negative-elevation Y-X-Y decomposition
for a separate GH axial research model. Do not claim clinical validation.
Ludewig et al. 2009 used an AC (posterior aspect) landmark rather than AA.
The atlas provides approximate AC/AA/TS/AI and epicondylar landmarks."""
from pathlib import Path
import numpy as np,json
from scipy.spatial.transform import Rotation as R
O=Path('work0800/results');G=json.load(open('work0730/results/rig-grid0730.json'));L={k:np.array(v)for k,v in G['fixture']['landmarks'].items()}
N=lambda a:np.linalg.norm(a,axis=-1)
def norm(v):return v/N(v)
def bframe(x,y,z):return R.from_matrix(np.stack([x,y,z],axis=-1))
def scap_frame(landmark):
 z=norm(L[landmark]-L['TS']);x=norm(np.cross(L['TS']-L[landmark],L['AI']-L[landmark]));
 if x@[0,0,-1]<0:x=-x
 return bframe(x,norm(np.cross(z,x)),z)
def hum_frame():
 y=norm(L['GH']-L['EL']);z=L['EL_LAT']-L['EL_MED'];z=norm(z-y*(z@y));x=norm(np.cross(y,z));return bframe(x,y,z)
Hf=hum_frame();Sfs={k:scap_frame(k)for k in ['AC','AA']};y=np.array([0.,1.,0.]);shaft=norm(L['EL']-L['GH'])
def decomp(M):
 v=M.apply(y);sin=N(v[[0,2]]);e=-np.arctan2(sin,v[1])
 if sin<1e-9:return None,float(np.rad2deg(e)),None
 p=np.arctan2(-v[0],-v[2]);s=R.from_euler('Y',p)*R.from_euler('X',e);q=s.inv()*M;mat=q.as_matrix();a=np.arctan2(mat[0,2],mat[2,2]);return tuple(np.rad2deg([p,e,a]))
def pose_angles(b,landmark):
 S=R.from_quat(b['scapula']['q'])*Sfs[landmark];H=R.from_quat(b['humerus']['q'])*Hf
 v=decomp(S.inv()*H);return v
if __name__=='__main__':
 out=[]
 for a in G['rows']:
  b=a['bones'];out.append({'angle':a['angle'],'plane':a['plane'],'anglesAC':pose_angles(b,'AC'),'anglesAA':pose_angles(b,'AA')})
  if a['plane'] in [0,40,90]and a['angle']in [0,10,15,30,60,90,120,135,170,180]:
   print(a['plane'],a['angle'],'AC',np.round(out[-1]['anglesAC'],2),'AA',np.round(out[-1]['anglesAA'],2))
 (O/'gh-stock-frames0800.json').write_text(json.dumps({'axes':{'SCAP_AC':Sfs['AC'].as_quat().tolist(),'SCAP_AA':Sfs['AA'].as_quat().tolist(),'HUM':Hf.as_quat().tolist()},'rows':out},indent=2))
