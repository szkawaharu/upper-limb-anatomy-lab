"""Exact original atlas shoulder bones and measured actual sampled rig pose
contact audit. Existing mesh/pose overlap is a model diagnostic, not a
clinical statement or authority to change actual bone motion/attachment."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,hashlib,subprocess,itertools
from scipy.spatial.transform import Rotation
from collections import Counter
D=Path('work0330');O=Path('work0700/results');P=O/'shoulder-rig-bones';P.mkdir(exist_ok=True);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);verified={x['id']:x for x in atlas['verified']};rig=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'))
keys={'scapula':'FMA13395','humerus':'FMA23130','clavicle':'FMA13322'}
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q};exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);classifyQ=ns['classifyQ']
def xq(v):return [tuple(Q.from_float(float(t))for t in x)for x in v]
parts={}
for k,fn in keys.items():
 raw=(Path('/tmp/atlas0530')/(fn+'.stl')).read_bytes();assert H(raw)==verified[fn]['sha256'];dtype=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(raw,dtype=dtype,offset=84,count=int.from_bytes(raw[80:84],'little'))['v'].astype(float).reshape(-1,3);v,ix=np.unique(v,axis=0,return_inverse=True);f=ix.reshape(-1,3).astype('<u4');X=np.c_[-(v[:,0]+14)*S,1.70+(v[:,2]-1341)*S,(v[:,1]+72)*S+.08];F=P/f'{k}-faces.u32';f.tofile(F);X32=X.astype('<f4');V=P/f'{k}-rest.f32';X32.tofile(V);parts[k]={'source':X,'F':f,'G':F,'Xq':xq(X32),'sourceSHA':H(X32.tobytes()),'facesSHA':H(f.tobytes())}
angles=(0,30,60,90,135,171);allR=[]
for a in angles:
 rr=next(r['bones']for r in rig['stockFrames']if r['angle']==a and r['yaw']==315)
 for k,p in parts.items():
  b=rr[k];rot=Rotation.from_quat(b['q']);Y=(rot.apply(p['source']-np.array(b['rest']))+np.array(b['p'])).astype('<f4');V=P/f'{k}-{a}.f32';Y.tofile(V);p['V']=V;p['Yq']=xq(Y)
 rows=[]
 for k,l in itertools.combinations(keys,2):
  p=parts[k];q=parts[l];out=P/f'{k}-{l}-{a}.u32';broad=json.loads(subprocess.check_output([str(D/'strict-broad0330'),str(p['V']),str(p['G']),str(q['V']),str(q['G']),str(out)],text=True));z=np.fromfile(out,'<u4').reshape(-1,2);hits=[];counts=Counter()
  for i,j in z:
   i,j=int(i),int(j);f=p['F'][i];g=q['F'][j];act,_=classifyQ([p['Yq'][v]for v in f],[q['Yq'][v]for v in g]);counts['act-'+act]+=1
   if act=='separated':continue
   rest,_=classifyQ([p['Xq'][v]for v in f],[q['Xq'][v]for v in g]);counts['rest-'+rest]+=1;hits.append([i,j,rest,act])
  row={'pair':[k,l],'counts':dict(counts),'actualHits':hits,'sourceSeparated':sum(x[2]=='separated'for x in hits),'candidateHashes':[H(p['V'].read_bytes()),H(q['V'].read_bytes())]};rows.append(row);print(a,k,l,len(hits),row['sourceSeparated'],flush=True)
 allR.append({'angle':a,'rows':rows})
(O/'shoulder-rig-bone-exact0700.json').write_text(json.dumps({'scope':__doc__,'source':{k:{x:p[x]for x in ('sourceSHA','facesSHA')}for k,p in parts.items()},'rows':allR,'releaseReady':False},separators=(',',':')))
