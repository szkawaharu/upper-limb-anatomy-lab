"""Diagnostic only: move only the axial setting while preserving the
requested humeral shaft direction and original SC/AC/GH connections. No
automatic or user axial change adopted; exact source triangle tests."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,subprocess
from scipy.spatial.transform import Rotation as R
from collections import Counter
D=Path('work0330');O=Path('work0800/results');P=Path('work0700/results/shoulder-rig-bones');B=O/'gh-sweep';B.mkdir(exist_ok=True);S=.00555
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q};exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);classifyQ=ns['classifyQ']
def xq(v):return [tuple(Q.from_float(float(t))for t in x)for x in v]
parts={}
for k in ['scapula','humerus']:
 X=np.fromfile(P/f'{k}-rest.f32','<f4').reshape(-1,3).astype(float);F=P/f'{k}-faces.u32';f=np.fromfile(F,'<u4').reshape(-1,3);parts[k]={'X':X,'F':F,'f':f}
g=json.load(open('work0730/results/rig-grid0730.json'));L={k:np.array(v)for k,v in g['fixture']['landmarks'].items()};shaft=L['EL']-L['GH'];shaft/=np.linalg.norm(shaft);epi=L['EL_LAT']-L['EL_MED'];epi/=np.linalg.norm(epi);lat=L['AA']-L['TS'];lat/=np.linalg.norm(lat)
def proxy(S,H):
 u=H.apply(shaft);a=S.apply(lat);b=H.apply(epi);a-=u*(a@u);b-=u*(b@u)
 return float(np.rad2deg(np.arctan2(u@np.cross(a,b),a@b)))
neutral=next(v['bones']for v in g['rows']if v['angle']==0 and v['plane']==0)
neutralProxy=proxy(R.from_quat(neutral['scapula']['q']),R.from_quat(neutral['humerus']['q']))
out=[]
for p,a in [(p,a) for p in [0,20,40,65,90] for a in [60,90,120,135,170,180]]:
 b=next(v['bones']for v in g['rows']if v['angle']==a and v['plane']==p);q=b['scapula'];s=parts['scapula'];h=parts['humerus'];Srot=R.from_quat(q['q']);X=(Srot.apply(s['X']-q['rest'])+q['p']).astype('<f4');X.tofile(B/'scap.f32');Xq=xq(X);q=b['humerus'];H=R.from_quat(q['q']);rows=[]
 for ax in range(-180,180,5):
  Hr=H*R.from_rotvec(shaft*np.deg2rad(ax));Y=(Hr.apply(h['X']-q['rest'])+q['p']).astype('<f4');Y.tofile(B/'hum.f32');broad=json.loads(subprocess.check_output([str(D/'strict-broad0330'),str(B/'scap.f32'),str(s['F']),str(B/'hum.f32'),str(h['F']),str(B/'tmp.u32')],text=True));hits=[]
  for i,j in np.fromfile(B/'tmp.u32','<u4').reshape(-1,2):
   i,j=int(i),int(j);f,k=s['f'][i],h['f'][j];ty,_=classifyQ([Xq[v]for v in f],xq(Y[k]))
   if ty!='separated':hits.append([i,j,ty])
  rows.append({'axialOffsetDeg':ax,'exactPairs':len(hits),'hits':hits,'shaftError':float(np.linalg.norm(H.apply(shaft)-Hr.apply(shaft))),'projectedEpicondylarAxisAngleDeg':proxy(Srot,Hr)})
 good=[r for r in rows if not r['exactPairs']]
 nearest=min(good,key=lambda q:abs(q['axialOffsetDeg'])) if good else None
 bad=[q['axialOffsetDeg'] for q in rows if q['exactPairs']];gap=max(np.diff(bad+[bad[0]+360])) if bad else 360;out.append({'plane':p,'angle':a,'rows':rows,'nearestClearSample':nearest,'neutralProxyDeg':neutralProxy,'maxGapBetweenCollidingSamplesDeg':float(gap),'full180ArcExcludedBySamples':bool(gap<180),'releaseReady':False});print(p,a,'colliding axial samples',len(bad),'max gap',gap,'full arc excluded',gap<180,flush=True);(O/'gh-full-axial-arc0800.json').write_text(json.dumps(out,separators=(',',':')))
