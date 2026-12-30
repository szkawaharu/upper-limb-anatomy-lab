"""Robust separation of the small owner-exact SLERP correction against
stored-linear stock trajectory. All affected faces (independent source
chart support on moving true owner nodes) are included. Inflate swept
AABB and every separating projection by conservative uniform correction
norm. Recursive same-time sweep, no assumption that prior exact gap
has sufficient margin. Unaffected faces rely on prior stored-linear
proof. Actual nonlinear app/medical/device acceptance not claimed."""
from pathlib import Path
import numpy as np,json,pickle,sys,hashlib,subprocess,time
from fractions import Fraction as Q
D=Path('work2000interp');B=Path('work2000advance');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest();R=Path('/tmp/stock-native1830-refine');m=sys.argv[1];a=float(sys.argv[2]);b=float(sys.argv[3]);O=D/f'owner-robust-{m}-{a:g}-{b:g}';O.mkdir(exist_ok=True);r=json.load(open(B/'independent-chart2000.json'));raw=(B/'independent-base-chart.pkl').read_bytes();assert H(raw)==r['baseSHA'];base=pickle.loads(raw);p=np.load(B/'expanded-source/compact-common-partition1200.npz');F=p['faces'];assert H(F.tobytes())==r['facesSHA'];g=np.load(f'work1300/results/low-grid-owner-{m}1300.npz');nodes=set(g['humerus'])|(set(g['scapula'])if m=='fixed'else set())
active=np.array([bool(q and q[0]==0 and any(i in nodes and w>0 for i,w in zip(q[1],q[2])))for q in base]);fids=np.flatnonzero(active[F].any(1));fp=O/'active-faces.u32';F[fids].astype('<u4').tofile(fp);fids.astype('<u4').tofile(O/'original-childIDs.u32')
owner=json.load(open('work1930interp/owner-preserving-prototype1930.json'));q=next(x for x in owner['rows']if x['mode']==m and x['interval']==[a,b]);radius=Q(q['maxNodeAdjustmentMm'])*S
# upward float for binary64 C++ input.
rad=np.nextafter(float(radius),np.inf);assert Q.from_float(float(rad))>=radius
paths={.8125:Path('work1830vertex/tent-pose-0.8125'),.828125:Path('work1930mid/prism-pose-0.828125'),.84375:Path('work1900higher/tent-pose-0.84375')}
A=[]
for x in [a,b]:
 d=paths[x];f=d/f'{m}-decoded.bin';v=json.load(open(d/f'{m}-split.json'));assert H(f.read_bytes())==v['decodedSHA'];A.append(str(f))
sr=json.load(open(R/'receipt.json'));p0=next(x for x in sr['poses']if x['angle']==a);p1=next(x for x in sr['poses']if x['angle']==b)
rows=[]
for q in sr['source']:
 k=q['id']
 if k=='v59Lat':continue
 f0=R/p0['files'][k]['name'];f1=R/p1['files'][k]['name'];g=R/'reference'/q['files']['faces']['name'];assert H(f0.read_bytes())==p0['files'][k]['sha'] and H(f1.read_bytes())==p1['files'][k]['sha'] and H(g.read_bytes())==q['files']['faces']['sha']
 args=['work2000interp/robust-sweep2000',*A,str(fp),str(f0),str(f1),str(g)]
 u=O/(k+'-near.u32');r0=json.loads(subprocess.check_output(args+[str(u),str(rad)],text=True));out=O/(k+'-unresolved.u32');r1=json.loads(subprocess.check_output(args+[str(u),str(out),'16',str(rad)],text=True));assert r0['unresolved']==r1['unresolved']+r1['subdivCertified'];rows.append({'muscle':k,'sweep':r0,'subdivision':r1});print(k,r0['sweptAabbPairs'],r1['unresolved'],flush=True)
o={'scope':__doc__,'mode':m,'interval':[a,b],'activeVertices':int(active.sum()),'activeFaces':len(fids),'radiusWorldUpper':str(Q.from_float(float(rad))),'maxOwnerAdjustmentMm':str(Q(q0))if False else str(radius/S),'rows':rows,'totalSweptPairs':sum(q['sweep']['sweptAabbPairs']for q in rows),'unresolved':sum(q['subdivision']['unresolved']for q in rows),'releaseReady':False};(O/'receipt.json').write_text(json.dumps(o,indent=2));print('COMPLETE',o['totalSweptPairs'],o['unresolved'],flush=True)
