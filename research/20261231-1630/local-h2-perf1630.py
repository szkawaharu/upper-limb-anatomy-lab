"""Matched actual WebKit full-H4-vs-local-H2 screen and instrumented capture
timing comparison. The capture includes QA overhead and GPU finish;
do not infer physical iPhone/iPad latency or interactive FPS."""
from pathlib import Path
import json,numpy as np,sys
from PIL import Image
D=Path(sys.argv[1]);P=Path(sys.argv[2]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));assert r['complete'] and len(r['frames'])==11 and not r['errors']
p=json.load(open(D/'local-h2-105-actual-proof1630.json'));assert p['rawFramesVerified']==11 and p['sameBodyRigCamera']
rows=[]
for yaw in [315,270]:
 pairs=[(i,x)for i,x in enumerate(r['frames'])if x['angle']==105 and x['yaw']==yaw and x['mode']in ['bonefull','localh2']]
 i,a=next((i,x)for i,x in pairs if x['mode']=='bonefull');j,b=next((i,x)for i,x in pairs if x['mode']=='localh2');assert all(a[k]==b[k]for k in ['camera','bones','fullPose','visible'])
 A=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGB'),dtype=np.int16);B=np.array(Image.open(D/f'trap-compare-{j}.png').convert('RGB'),dtype=np.int16);dv=np.abs(A-B);rows.append({'angle':105,'yaw':yaw,'changedPixels':int((dv.max(2)>0).sum()),'pixelsRGBDifferenceOver5':int((dv.max(2)>5).sum()),'meanAbsRGB':float(dv.mean()),'maxRGBDifference':int(dv.max()),'fullCapture':{k:a['capture'][k] for k in ['js','finish','totals']},'hybridCapture':{k:b['capture'][k]for k in ['js','finish','totals']},'fullDraws':a['draws'],'hybridDraws':b['draws']})
full=next(x for x in m['rows']if x['mode']=='bonefull');hyb=next(x for x in m['rows']if x['mode']=='localh2')
o={'scope':__doc__,'middleFacesFull':full['faces'],'middleFacesLocalH2':hyb['faces'],'middleVerticesFull':full['vertices'],'middleVerticesLocalH2':hyb['vertices'],'faceIncreasePercent':100*(hyb['faces']/full['faces']-1),'rows':rows,'releaseReady':False};(D/'local-h2-105-perf1630.json').write_text(json.dumps(o,indent=2));print(json.dumps(o,indent=2))
