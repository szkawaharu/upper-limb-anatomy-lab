"""Measure actual sampled midpoint vs stored-linear endpoint positions on same
native stock arrays and independent LAT split candidate. No bound between samples; LAT candidate's full numerical acceptance is separate."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation,Slerp
H=lambda b:hashlib.sha256(b).hexdigest();D=Path('work0200rig');G=Path('work0200rig');R=Path('/tmp/stock-native0200-merge');S=.00555
import sys
angles=[float(v) for v in sys.argv[1:4]];r=json.load(open(R/'receipt.json'));q=[next(p for p in r['poses']if p['angle']==a)for a in angles];out=[]
def load(path,h,dt):
 b=path.read_bytes();assert H(b)==h;return np.frombuffer(b,dt).reshape(-1,3).astype(float)
def stats(V0,V,V1):
 assert V0.shape==V.shape==V1.shape;d=np.linalg.norm(V-(V0+V1)*.5,axis=1)/S
 return dict(vertices=len(d),maxMm=float(d.max()),p95Mm=float(np.quantile(d,.95)),p99Mm=float(np.quantile(d,.99)),meanMm=float(d.mean()),above0_01mm=int((d>.01).sum()),maxVertex=int(d.argmax()))
for p in r['source']:
 m=p['id'];vs=[]
 for pose in q:
  t=pose['files'][m];vs.append(load(R/t['name'],t['sha'],'<f4'))
 out.append(dict(model='stock',muscle=m,**stats(*vs)))
for m in ['fixed','slide']:
 vs=[]
 for a in angles:
  p=(Path('work0200midCfix'if m=='slide'else 'work0200midC')/f'prism-pose-{a:.12g}' if a==1.296875 else Path('work0200repair'if m=='fixed'else 'work0200guard')/f'prism-pose-{a:.12g}' if a==1.3125 else Path(sys.argv[4])/f'prism-pose-{a:.12g}' if a==angles[1] else Path('work0200anchors')/f'pose-{a:.12g}');t=json.load(open(p/f'{m}-split.json'));assert t['angle']==a and t['originalOwnerHighExact'];vs.append(load(p/f'{m}-decoded.bin',t['decodedSHA'],'<f8'))
 out.append(dict(model=m,muscle='v59Lat',**stats(*vs)))
rig=json.load(open(G/'rig-merged0200.json'));bones=[];keys=set.union(*(set(rig[f'{a:.12g}'])for a in angles));iden={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
for k in sorted(keys):
 t=[rig[f'{a:.12g}'].get(k,iden)for a in angles];assert t[0]['rest']==t[1]['rest']==t[2]['rest'];rr=Rotation.from_quat([t[0]['q'],t[2]['q']]);target=Slerp([0,1],rr)(.5);actual=Rotation.from_quat(t[1]['q']);p=np.array([z['p']for z in t]);bones.append(dict(bone=k,translationMidResidualMm=float(np.linalg.norm(p[1]-(p[0]+p[2])*.5)/S),rotationMidResidualDeg=float(np.rad2deg((target.inv()*actual).magnitude()))))
o=dict(scope=__doc__,angles=angles,rows=out,bones=bones,releaseReady=False)
(D/f'midpoint-error0200-{angles[1]:.12g}.json').write_text(json.dumps(o,indent=2));print(json.dumps(sorted(out,key=lambda x:x['maxMm'],reverse=True)[:6],indent=1));print(sorted(bones,key=lambda x:x['rotationMidResidualDeg'],reverse=True)[:3])
