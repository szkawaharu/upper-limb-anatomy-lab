"""Independent healthy active-motion comparison from Aliaj et al.,
CC BY 4.0 v6 https://doi.org/10.5281/zenodo.7542486.
Right humerus/scapula and synchronized torso orientations. Compute
coordinate-invariant relative rotation magnitudes in exact consecutive-frame Slerp humerothoracic elevation crossings. Not a patient-specific fit or medical validation.
No individual demographic data or source imagery is retained."""
from pathlib import Path
import hashlib,zipfile,json,subprocess,csv,io,re,math
import numpy as np
from scipy.spatial.transform import Rotation as R, Slerp
W=Path('test-results/v077-active-shoulder-compare-0330');W.mkdir(parents=True,exist_ok=True)
P=Path('/tmp/v077-active-compare-0330');P.mkdir(exist_ok=True)
def get(n,md):
 p=P/n;subprocess.run(['curl','-fsSL','--retry','2','--connect-timeout','20','--max-time','240','https://zenodo.org/records/7542486/files/'+n+'?download=1','-o',str(p)],check=True);b=p.read_bytes();assert hashlib.md5(b).hexdigest()==md
 return p,{'name':n,'MD5':md,'SHA256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
def sha(b):return hashlib.sha256(b).hexdigest()
def parse(b):
 return list(csv.reader(io.StringIO(b.decode('utf-8-sig')),skipinitialspace=True))
def quat(b):
 a=parse(b);hdr=[x.strip().lower()for x in a[0]];assert all('quat_'+k in hdr for k in 'xyzw'),hdr
 q=np.array([[float(r[hdr.index('quat_'+k)])for k in 'xyzw']for r in a[1:]if r],float)
 assert np.isfinite(q).all() and np.max(abs(np.linalg.norm(q,axis=1)-1))<.01
 fr=np.array([int(r[hdr.index('frame')])for r in a[1:]if r],int)if 'frame'in hdr else None
 return R.from_quat(q),fr
def stats(x):
 a=np.array(x,float);return {'n':int(a.size),'min':float(a.min()),'median':float(np.median(a)),'p95':float(np.quantile(a,.95)),'max':float(a.max())}
def get_rotation_calibration(b):
 a=parse(b);hdr=[x.strip().lower()for x in a[0]]
 if all('q_'+k in hdr for k in 'xyzw'):
  assert len(a)==2;v=np.array([float(a[1][hdr.index('q_'+k)])for k in 'xyzw']);assert np.isfinite(v).all() and abs(np.linalg.norm(v)-1)<.01;return R.from_quat(v),'documented q_wxyz F_T_V header'
 if all('quat_'+k in hdr for k in 'xyzw'):
  q,_=quat(b);assert len(q)==1;return q[0],'quaternion header'
 # Permit a declared 4x4 homogeneous matrix only, not arbitrary ordering.
 for rows in [a,a[1:]]:
  try:m=np.array([[float(y)for y in x]for x in rows if x],float)
  except (ValueError,TypeError):continue
  if m.shape==(4,4) and np.allclose(m[3],[0,0,0,1]) and np.allclose(m[:3,:3].T@m[:3,:3],np.eye(3),atol=.001) and np.linalg.det(m[:3,:3])>.99:return R.from_matrix(m[:3,:3]),'homogeneous matrix'
 raise ValueError('unknown F_T_V format '+repr(a[:5]))
def model():
 j=json.loads(Path('research/v077-20261229-0330-original-p90-rig.json').read_text());q={}
 for k,p in j['poses'].items():
  s=R.from_quat(p['scapula']['q']);h=R.from_quat(p['humerus']['q']);q[int(k)]={'HT':h,'ST':s,'GH':s.inv()*h}
 return {f'{a}-{b}':{k:float(np.degrees((q[a][k].inv()*q[b][k]).magnitude()))for k in q[a]}for a,b in [(50,55),(55,90),(50,90)]}
angles=[50,55,90]
out={'scope':__doc__,'sources':[],'modelNominalRelativeRotationDegrees':model(),'participants':[],'releaseReady':False}
def save():(W/'receipt.json').write_text(json.dumps(out,indent=2))
try:
 c,meta=get('code.zip','bf6619aa8c7df175b1a102c0a997df8b');out['sources'].append(meta)
 with zipfile.ZipFile(c)as z:
  src=z.read('code/database.py').decode();i=src.index('def trajectories_from_trial');snippet=src[i:i+6000];print('AUTHOR_TRANSFORM',snippet,flush=True)
  for pat in ['def f_t_v','def fluor','F_T_V','humerus_landmarks']:
   i=src.find(pat)
   if i>=0:print('AUTHOR_FORMAT',pat,src[max(0,i-150):i+1100],flush=True)
  # Independently implement the same expressed base transform and frame synchronization.
  out['authorCodeSHA256']=sha(src.encode())
 pdf,meta=get('README.pdf','844fee963e57f866389d3d520b111e26');out['sources'].append(meta)
 try:
  from pypdf import PdfReader
  txt='\n'.join(x.extract_text()or''for x in PdfReader(pdf).pages);print('AUTHOR_README',txt[:25000],flush=True)
 except Exception as e:print('README_PARSE',str(e),flush=True)
 p,meta=get('database.zip','75788589583bdbab5834faee328db247');out['sources'].append(meta);save()
 with zipfile.ZipFile(p)as z:
  paths=z.namelist();troots=sorted({n.rsplit('/',1)[0]for n in paths if n.endswith('_humerus_biplane_avgSmooth.csv') and re.search(r'_(FE|CA|SA)_t\d+',n)})
  # Group subject anonymized indices, do not retain name/age/sex in results.
  groups=sorted({q.split('/')[1]for q in troots});assert len(groups)==20
  for idx,g in enumerate(groups):
   row={'subjectIndex':idx+1,'trials':[]};static=f'database/{g}/Static/{g}'
   try:
    cal=z.read(static+'_F_T_V.csv');F_V,fmt=get_rotation_calibration(cal)
    land=z.read(static+'_humerus_landmarks.csv');landrows=parse(land)
    if idx==0:print('CALIBRATION_FORMAT',repr(parse(cal)[:5]),'LANDMARK_NAMES',[v[0]for v in landrows[:12]],flush=True)
    for root in [n for n in troots if n.split('/')[1]==g]:
     file=root+'/'+root.split('/')[-1];motion=re.search(r'_(FE|CA|SA)_t\d+',file).group(1)
     try:
      Hb=z.read(file+'_humerus_biplane_avgSmooth.csv');Sb=z.read(file+'_scapula_biplane_avgSmooth.csv');Tb=z.read(file+'_torso.csv');Eb=z.read(file+'_vicon_endpts.csv')
      H,fh=quat(Hb);S,fs=quat(Sb);T,_=quat(Tb);assert np.array_equal(fh,fs)
      ep=np.array(parse(Eb)[1],int);assert len(ep)==2 and ep[0]>=1
      # Author says Vicon endpoints are one-based inclusive. Biplane frame labels are one-based; keep matched subset.
      sync=ep[0]-1+(fh-1);assert sync.min()>=0 and sync.max()<len(T) and sync.max()<ep[1]
      TF=F_V*T[sync]
      ht=TF.inv()*H;st=TF.inv()*S;gh=S.inv()*H
      # In ISB anatomical axes the long humeral superior axis is +Y;
      # its angle to torso superior +Y is humerothoracic elevation.
      hm=ht.as_matrix();e=np.degrees(np.arccos(np.clip(hm[:,1,1],-1,1)))
      # Analyze raising phase up to maximum HT; report actual range, accept only bins with nearby measured samples.
      end=int(np.argmax(e));e=e[:end+1];ht=ht[:end+1];st=st[:end+1];gh=gh[:end+1]
      tr={'motion':motion,'frames':len(e),'rangeHTDegrees':[float(e.min()),float(e.max())],'calibrationFormat':fmt,'sourceSHAs':{'H':sha(Hb),'S':sha(Sb),'T':sha(Tb),'endpts':sha(Eb),'F_T_V':sha(cal),'landmarks':sha(land)},'bins':{},'pairs':{}}
      qs={}
      # The 100 Hz samples often have only one point in ±1°, so use exact
      # first ascending crossing. Interpolate ORIGINAL synchronized bone
      # quaternions within two measured consecutive frames, never extrapolate
      # or use an untracked gap. Find angle root after quaternion interpolation.
      for a in angles:
       possible=np.flatnonzero((e[:-1]<=a)&(e[1:]>=a)&(e[1:]>e[:-1]))
       possible=[int(i)for i in possible if fh[i+1]-fh[i]<=2 and e[i+1]-e[i]<=3.0]
       if not possible:tr['bins'][str(a)]={'n':0,'qualified':False,'reason':'no consecutive measured ascending bracket <=3 degrees'};continue
       i=possible[0];h2=Slerp([0,1],H[i:i+2]);s2=Slerp([0,1],S[i:i+2]);t2=Slerp([0,1],TF[i:i+2])
       def at(v):
        ph=h2([v])[0];ps=s2([v])[0];pt=t2([v])[0]
        return {'HT':pt.inv()*ph,'ST':pt.inv()*ps,'GH':ps.inv()*ph}
       def elev(q):return float(np.degrees(np.arccos(np.clip(q['HT'].as_matrix()[1,1],-1,1))))
       lo,hi=0.,1.
       for _ in range(24):
        mid=(lo+hi)/2
        if elev(at(mid))<a:lo=mid
        else:hi=mid
       v=(lo+hi)/2;q=at(v);actual=elev(q);assert abs(actual-a)<1e-5
       closure=float(np.degrees(((q['ST']*q['GH']).inv()*q['HT']).magnitude()));assert closure<1e-5
       qs[a]=q;tr['bins'][str(a)]={'n':2,'qualified':True,'method':'within measured consecutive-frame Slerp crossing','bracketAngles':[float(e[i]),float(e[i+1])],'frameNumbers':[int(fh[i]),int(fh[i+1])],'alpha':float(v),'actualHTDegrees':actual,'closureMaxDeg':closure}
      for a,b in [(50,55),(55,90),(50,90)]:
       if a in qs and b in qs:tr['pairs'][f'{a}-{b}']={k:float(np.degrees((qs[a][k].inv()*qs[b][k]).magnitude()))for k in qs[a]}
      row['trials'].append(tr)
     except Exception as ex:row['trials'].append({'motion':motion,'error':str(ex)})
   except Exception as ex:row['error']=str(ex)
   out['participants'].append(row);save()
 out['aggregate']={}
 for motion in ['FE','SA','CA']:
  out['aggregate'][motion]={}
  for pair in ['50-55','55-90','50-90']:
   per=[]
   for p in out['participants']:
    rows=[t['pairs'][pair]for t in p['trials']if t['motion']==motion and pair in t.get('pairs',{})]
    if rows:per.append({k:float(np.median([r[k]for r in rows]))for k in rows[0]})
   out['aggregate'][motion][pair]={k:stats([r[k]for r in per])for k in ['HT','ST','GH']}if per else {}
 out['complete']=len(out['participants'])==20
 out['validFECount50to90']=out['aggregate']['FE']['50-90'].get('ST',{}).get('n',0)
 save();print('ACTIVE_AGGREGATE',json.dumps(out['aggregate']),flush=True);print('MODEL',json.dumps(out['modelNominalRelativeRotationDegrees']),flush=True);print('ACTIVE_TRIAL_STATUS',json.dumps([{'subjectIndex':p['subjectIndex'],'error':p.get('error'),'trials':[{'motion':t['motion'],'range':t.get('rangeHTDegrees'),'error':t.get('error'),'bins':{k:v['n']for k,v in t.get('bins',{}).items()}}for t in p['trials']]}for p in out['participants']]),flush=True)
 assert out['validFECount50to90']>=10
finally:save()
