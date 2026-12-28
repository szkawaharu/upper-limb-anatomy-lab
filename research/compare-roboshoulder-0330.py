"""Independent open cadaver kinematics benchmark, Moissenet, CC-BY-4.0,
https://doi.org/10.5281/zenodo.21102041. Relative orientation magnitude
comparison over matched *nominal* control/HT elevation bins only. Five right
shoulders, no patient-specific registration, no clinical/release claim.
CSV convention verified from author's ComputeKinematics.m (a7a5e2f...):
right ST/AC middle angle negated for reported sign, SC unchanged, GH XZY.
We undo reported sign only, independently calculate quaternions, no toolbox code."""
from pathlib import Path
import csv,hashlib,zipfile,json,subprocess,io,math,statistics,concurrent.futures
from urllib.parse import quote
W=Path('test-results/v077-roboshoulder-compare-0330');W.mkdir(parents=True,exist_ok=True)
P=Path('/tmp/v077-robo-compare-0330');P.mkdir(exist_ok=True)
manifest={'RS001_R':'29c043876b078d36f7e1299afa318e25','RS002_R':'3179e31e9b1e475d268b733b7d46d0ae','RS003_R':'494cbf60509ef8aa96c9f9a5edde6291','RS004_R':'a537d8258812bdc049b9647a027e3444','RS005_R':'6b883e447377aa11d4c529fd66e408e8'}
angles=[50.,55.,90.]
def qm(a,b):
 x,y,z,w=a;X,Y,Z,W=b
 return [w*X+x*W+y*Z-z*Y,w*Y-x*Z+y*W+z*X,w*Z+x*Y-y*X+z*W,w*W-x*X-y*Y-z*Z]
def qi(a):return [-a[0],-a[1],-a[2],a[3]]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def norm(q):
 n=math.sqrt(dot(q,q));return [x/n for x in q]
def qa(axis,v):
 z=math.radians(v)/2;return [math.sin(z) if k==axis else 0. for k in 'XYZ']+[math.cos(z)]
def euler(seq,aa):
 q=[0.,0.,0.,1.]
 for k,v in zip(seq,aa):q=qm(q,qa(k,v))
 return norm(q)
def geo(a,b):return math.degrees(2*math.acos(max(-1.,min(1.,abs(dot(norm(a),norm(b)))))))
def meanq(rows):
 a=rows[0];v=[0.,0.,0.,0.]
 for q in rows:
  sign=1 if dot(q,a)>=0 else -1
  v=[c+sign*d for c,d in zip(v,q)]
 return norm(v)
def quant(v,p):
 x=sorted(v);return x[math.floor((len(x)-1)*p)]
def stats(v):return {'n':len(v),'min':min(v),'median':statistics.median(v),'p95':quant(v,.95),'max':max(v)}
def model():
 q=json.loads(Path('research/v077-20261229-0330-original-p90-rig.json').read_text());out={}
 for key,row in q['poses'].items():
  c=row['clavicle']['q'];s=row['scapula']['q'];h=row['humerus']['q']
  out[key]={'HT':h,'SC':c,'ST':s,'AC':qm(qi(c),s),'GH':qm(qi(s),h)}
 return {f'{int(a)}-{int(b)}':{k:geo(out[str(int(a))][k],out[str(int(b))][k])for k in ['HT','GH','ST','AC','SC']}for a,b in [(50,55),(55,90),(50,90)]}
def source(id,expected):
 path=P/(id+'.zip')
 subprocess.run(['curl','-fsSL','--retry','2','--connect-timeout','30','--max-time','240','https://zenodo.org/records/21102041/files/'+quote(id+'.zip')+'?download=1','-o',str(path)],check=True)
 b=path.read_bytes();assert hashlib.md5(b).hexdigest()==expected
 out={'id':id,'archiveMD5':expected,'archiveSHA256':hashlib.sha256(b).hexdigest(),'motions':[]}
 with zipfile.ZipFile(path) as z:
  for motion in ['AA','FE']:
   file=next(n for n in z.namelist()if n.endswith(f'Native_{motion}_kinematics.csv'));data=z.read(file);r=csv.reader(io.StringIO(data.decode('utf-8-sig')));h1=next(r);h2=next(r)
   assert len(h1)==len(h2)==31 and 'Scapulothoracic joint (YXZ)' in h1[13] and 'Sternoclavicular joint (YXZ)'in h1[25] and 'Glenohumeral joint (XZY)'in h1[7]
   samples={a:[]for a in angles};all_ht=[];bad=0
   for v in r:
    if len(v)!=31:bad+=1;continue
    try:
     x=[float(y)for y in v]
    except ValueError:bad+=1;continue
    if not all(math.isfinite(y)for y in x):bad+=1;continue
    if abs(x[0]-x[2])>1e-7:raise ValueError('HT bin column mismatch')
    all_ht.append(x[0])
    for a in angles:
     if abs(x[0]-a)<=.75:samples[a].append(x)
   bins={};qs={}
   for a,rows in samples.items():
    if len(rows)<4:bins[str(int(a))]={'n':len(rows),'qualified':False};continue
    # Right-side sign convention per source, mobile/intrinsic axes.
    transforms={k:[]for k in ['ST','AC','SC','GH']}
    for x in rows:
     transforms['ST'].append(euler('YXZ',[x[13],-x[14],x[15]]))
     transforms['AC'].append(euler('YXZ',[x[19],-x[20],x[21]]))
     transforms['SC'].append(euler('YXZ',[x[25],x[26],x[27]]))
     transforms['GH'].append(euler('XZY',[x[7],x[8],x[9]]))
    mean={k:meanq(q)for k,q in transforms.items()};qs[a]=mean
    # Independent closure: SC + AC (both same clavicle frame) must reproduce ST orientation.
    closure=[geo(qm(c,d),s)for c,d,s in zip(transforms['SC'],transforms['AC'],transforms['ST'])]
    bins[str(int(a))]={'n':len(rows),'qualified':True,'actualHT':stats([x[0]for x in rows]),'plane':stats([x[1]for x in rows]),'axialReported':stats([x[3]for x in rows]),'jointAnglesMedian':{k:[statistics.median(x[i]for x in rows)for i in ix]for k,ix in [('ST',[13,14,15]),('AC',[19,20,21]),('SC',[25,26,27]),('GH',[7,8,9])]},'orientationSpread':{k:stats([geo(mean[k],v)for v in q])for k,q in transforms.items()},'SC_AC_ST_closureDegrees':stats(closure),'meanQuaternion':mean}
   pairs={}
   for a,b in [(50,55),(55,90),(50,90)]:
    if a in qs and b in qs:pairs[f'{a}-{b}']={k:geo(qs[a][k],qs[b][k])for k in qs[a]}
   out['motions'].append({'motion':motion,'file':file,'tableSHA256':hashlib.sha256(data).hexdigest(),'finiteRows':len(all_ht),'excludedRows':bad,'HT_range':[min(all_ht),max(all_ht)],'bins':bins,'relativeRotationDegrees':pairs})
 return out
out={'scope':__doc__,'sourceDOI':'10.5281/zenodo.21102041','modelNominalRelativeRotationDegrees':model(),'specimens':[],'releaseReady':False}
def save():(W/'receipt.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
with concurrent.futures.ThreadPoolExecutor(max_workers=2)as pool:
 fs={pool.submit(source,id,md):id for id,md in manifest.items()}
 for f in concurrent.futures.as_completed(fs):
  try:r=f.result();out['specimens'].append(r);print('SPECIMEN',r['id'],json.dumps([{'motion':x['motion'],'range':x['HT_range'],'binCounts':{k:v['n']for k,v in x['bins'].items()},'relative':x['relativeRotationDegrees'],'closure':{k:v.get('SC_AC_ST_closureDegrees',{}).get('p95')for k,v in x['bins'].items()}}for x in r['motions']]),flush=True)
  except Exception as e:out.setdefault('errors',[]).append({'id':fs[f],'error':str(e)});print('SOURCE ERROR',repr(e),flush=True)
  save()
out['specimens'].sort(key=lambda x:x['id']);out['aggregate']={}
for motion in ['AA','FE']:
 out['aggregate'][motion]={}
 for pair in ['50-55','55-90','50-90']:
  m=[q['relativeRotationDegrees'][pair]for s in out['specimens']for q in s['motions']if q['motion']==motion and pair in q['relativeRotationDegrees']]
  out['aggregate'][motion][pair]={k:stats([x[k]for x in m])for k in ['GH','ST','AC','SC']}if m else {}
out['complete']=len(out['specimens'])==5 and not out.get('errors');save()
print('MODEL',json.dumps(out['modelNominalRelativeRotationDegrees']),flush=True)
print('AGGREGATE',json.dumps(out['aggregate']),flush=True)
assert out['complete']
