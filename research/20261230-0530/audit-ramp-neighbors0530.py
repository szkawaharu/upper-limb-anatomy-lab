"""Same-body seven exact source poses, 15 stock neighbor muscles and exact
native latissimus. Changed upper-trapezius face relative contact compared
with original exact trapezius at same actual source pose. Original conservative
broadphase + SAT, rational exact for near pairs. No clinical/interval claim."""
import json,hashlib,numpy as np,sys
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import vtk
R=Path('research');H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);EPS=1e-7;S=.00555
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'))
s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('cfg=json.loads')],'old SAT/broadphase helper','exec'))
D=Path('../corrected0530');assert hashlib.file_digest(open('../corrected0530.zip','rb'),'sha256').hexdigest()=='0a8450f86310f5ff18c2b0337566b4fb8adf9df39cf2d4a964aa4b6a4d6ea560';r=json.load(open(D/'receipt.json'));assert r['complete']and not r['errors'] and len(r['poses'])==7
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');qpath=Path('/tmp/ramp0530.npz');assert hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest()=='422793bec4baebbbe17cafb48b20bdbb4d3e1e2ae2982c2a8db17148b4ec61ee';q=np.load(qpath);F=p['sourceFaces'];A=p['anglesDeg'];B=p['nodesWorldFloat32'];I=q['index'];Z=B.copy();Z[:,I]=q['position'];cf=np.flatnonzero(np.isin(F,I).any(1));Glat=np.fromfile('/tmp/latposes0530/faces.u32','<u4').reshape(-1,3);assert H(Glat.tobytes())=='2418f315928ce002cf3e18abb768ffe835a3d6b8c57db4f1915da4716bc6faff';refs={q['angle']:q['sha']for q in json.load(open(R/'20261230-0230/field-reference-hashes0200.json'))};rig=json.load(open('/tmp/native-lat0530/expected-bones.json'))
def audit(v,w,G):
 a=v[F[cf]].astype(float)/S;b=w[G].astype(float)/S;h=set();u=set();count=0;ex=0
 for i,j in broad(a,b):
  count+=len(i)
  for k in range(0,len(i),3000):
   aa=i[k:k+3000];bb=j[k:k+3000];sel=sat(a[aa],b[bb])<=EPS
   for x,y in zip(aa[sel],bb[sel]):
    x=int(cf[x]);y=int(y);kind,_=classify(v[F[x]],w[G[y]]);ex+=1
    if kind=='degenerate':u.add((x,y))
    elif kind!='separated':h.add((x,y))
 return h,u,count,ex
out={'scope':__doc__,'candidateSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'sourceSHA':str(q['sourceSHA']),'artifact':18182356654,'rows':[],'releaseReady':False};o=Path('../stage/research/20261230-0530/ramp-neighbor-seven0530.json')
for pose,frame in zip(r['poses'],r['frames']):
 angle=pose['fullPose']['elev'];assert pose['bones']==frame['base']['bones']==frame['corrected']['bones'];rb=rig[str(angle)];assert all(np.max(np.abs(np.array(pose['bones'][n][k])-np.array(rb[n][k])))<=1e-12 for n in rb for k in rb[n]);i=np.searchsorted(A,angle);assert A[i]==angle
 assert H(B[i].tobytes())==frame['base']['trapUpload']['position']and H(Z[i].tobytes())==frame['corrected']['trapUpload']['position'];count=0
 for row in pose['rows']:
  name=row['id'];ifskip=name=='v59TrapUpper'; 
  if ifskip:continue
  if name=='v59Lat':
   raw=Path('/tmp/latposes0530/'+str(angle)+'.f32').read_bytes();assert H(raw)==refs[angle]==frame['base']['gpu']['position'];w=np.frombuffer(raw,'<f4').reshape(-1,3);G=Glat
  else:
   raw=(D/'stock'/row['positions']['file']).read_bytes();g=(D/'stock'/row['faces']['file']).read_bytes();assert H(raw)==row['positions']['sha']and H(g)==row['faces']['sha'];w=np.frombuffer(raw,'<f4').reshape(-1,3);G=np.frombuffer(g,'<u4').reshape(-1,3)
  b,u,n,c=audit(B[i],w,G);z,v,m,d=audit(Z[i],w,G);rr={'angle':angle,'other':name,'baseline':len(b),'candidate':len(z),'new':len(z-b),'removed':len(b-z),'newUncertain':len(v-u),'newPairs':sorted(z-b),'uncertainPairs':sorted(v-u),'baseBroad':n,'candidateBroad':m,'exactTests':[c,d]};out['rows'].append(rr);count+=1
  if rr['new']or rr['newUncertain']:print(rr,flush=True)
 assert count==16;print('angle',angle,'new',sum(x['new']for x in out['rows']if x['angle']==angle),'removed',sum(x['removed']for x in out['rows']if x['angle']==angle),flush=True);o.write_text(json.dumps(out,indent=2))
out['complete']=len(out['rows'])==112;out['summary']={'new':sum(r['new']for r in out['rows']),'removed':sum(r['removed']for r in out['rows']),'newUncertain':sum(r['newUncertain']for r in out['rows'])};o.write_text(json.dumps(out,indent=2));print(out['summary'],flush=True)
