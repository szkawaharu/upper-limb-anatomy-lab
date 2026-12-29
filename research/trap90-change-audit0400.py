"""Audit exact changed upper trapezius F32 vertices against all 16 same-body
other muscles, nonadjacent self, shared vertex/edge exact simplex, and all
82 pinned bone structures sampled rest-relative. No continuous or release claim."""
from pathlib import Path
import json,hashlib,sys,re
R=Path('research')
# prior helper source readers plus source-relative SAT+VTK.
s=(R/'four90-pair0330.py').read_text();exec(compile(s[:s.index("res={'scope'")],'four90 source helper','exec'))
x,y,f,c=reg['trap'];C=c
O=Path('/tmp/shoulder0400');name=sys.argv[3] if len(sys.argv)>3 else 'trap-edge-0.75-0400.npz';file=O/name
q=np.load(file);idx=q['index'];z=y.copy();z[idx]=q['position'].astype(float)/S;assert not c[idx].any() and np.array_equal(z[c],y[c]);cf=np.flatnonzero(np.isin(f,idx).any(1))
# Exact same-body stock geometry verified.
A=Path('/tmp/stock90-0330');assert H(Path('/tmp/stock90-0330.zip').read_bytes())=='47f1d430a5198b7ae301cf644fbdd33b22d4ff17ea025a938fe1b46e4a59ef80'
r=json.load(open(A/'receipt.json'));poser=next(x for x in r['poses']if x['fullPose']['elev']==90);assert poser['bones']==cfg['rig']
stock={}
def arr(row,k,dtype):
 b=(A/row[k]['file']).read_bytes();assert H(b)==row[k]['sha'] and len(b)==row[k]['bytes'];return np.frombuffer(b,dtype)
for row in poser['rows']:
 X=arr(row,'rest','<f4').reshape(-1,3).astype(float)/S;Y=arr(row,'positions','<f4').reshape(-1,3).astype(float)/S;F=arr(row,'faces','<u4').reshape(-1,3).astype(int);stock[row['id']]=(X,Y,F)
names={'mid':'v60DeltMid','post':'v60DeltPost','trap':'v59TrapUpper','lat':'v59Lat'};other={k:v for k,v in stock.items()if k not in names.values()}
for k in ['mid','post','lat']:
 X,Y,F,_=reg[k];other[k]=(X,Y,F)
# Baselines are exact changed-face subset against complete other mesh, same source and IDs.
s=(R/'four90-wholebody0330.py').read_text();exec(compile(s[s.index('def selpairs('):s.index("out={'scope'")],'changed-pair helper','exec'))
out={'scope':__doc__,'candidateName':name,'deltaSHA':H(file.read_bytes()),'changedVertices':len(idx),'changedFaces':len(cf),'other':[],'self':{},'shared':{},'bones':[],'releaseReady':False}
p=O/(file.stem+'-audit.json')
def save():p.write_text(json.dumps(out,indent=2))
for n,(X,Y,F) in other.items():
 ids=np.arange(len(F));b=selpairs(y[f[cf]],Y[F],cf,ids);a=selpairs(z[f[cf]],Y[F],cf,ids);new=a[0]-b[0];old=b[0]-a[0];unc=a[1]-b[1]
 # Retain explicit witness identities for a subsequent constrained solve.
 row={'other':n,'baselineAffected':len(b[0]),'candidateAffected':len(a[0]),'newRelativePose':len(new),'removedRelativePose':len(old),'newUncertain':len(unc),'newPairs':sorted(new),'uncertainPairs':sorted(unc)}
 out['other'].append(row);print(n,row['newRelativePose'],row['removedRelativePose'],row['newUncertain'],flush=True);save()
if '--no-bones' in sys.argv:exit()
ii=np.arange(len(f));b=selpairs(y[f[cf]],y[f],cf,ii,True,f,f);a=selpairs(z[f[cf]],z[f],cf,ii,True,f,f)
out['self']={'baselineAffected':len(b[0]),'candidateAffected':len(a[0]),'newRelativePose':len(a[0]-b[0]),'removedRelativePose':len(b[0]-a[0]),'newUncertain':len(a[1]-b[1]),'newPairs':sorted(a[0]-b[0]),'sharedVertexExcluded':True};print('self',out['self'],flush=True);save()
# Exact rational shared topology test. Reuse certified classifier.
from fractions import Fraction as Q
from collections import Counter
s2=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s2[s2.index('def add('):s2.index('# Reuse original source')],'rational helper','exec'))
byv=[[]for _ in range(len(x))]
for j,ff in enumerate(f):
 for v in ff:byv[v].append(j)
pairs=set()
for j in cf:
 for v in f[j]:
  for m in byv[v]:
   if m!=j:pairs.add(tuple(sorted((int(j),int(m)))))
def diagnose(v):
 v=(v*S).astype('<f4');o={};counts=Counter()
 for i,j in sorted(pairs):
  a,b=f[i],f[j];common=set(a)&set(b);t,l=classify(v[a],v[b]);counts[t]+=1;expected=Q(0)
  if len(common)==2:
   u,w=map(lambda i:exact([v[i]])[0],sorted(common));expected=norm2(sub(u,w))
  bad=(t=='degenerate' or t=='area' or len(common)==1 and t=='segment' or len(common)==2 and (t!='segment' or l!=expected) or len(common)>2)
  if bad:o[(i,j)]=(t,float(l),len(common))
 return o,counts
b,bc=diagnose(y);a,ac=diagnose(z);out['shared']={'adjacentPairs':len(pairs),'baselineTypes':dict(bc),'trialTypes':dict(ac),'baselineBeyondSimplex':len(b),'trialBeyondSimplex':len(a),'newBeyondSimplex':len(a.keys()-b.keys()),'removedBeyondSimplex':len(b.keys()-a.keys()),'newPairs':sorted(a.keys()-b.keys())};print('shared',out['shared'],flush=True);save()
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
AT=Path('/tmp/upper-limb-atlas');s=S;h=(R/'fixed_contact0530.py').read_text();exec(compile(h[h.index('class Bone:'):h.index('rows=[]')],'bone helper','exec'))
atlas=json.load(open('/tmp/atlas-receipt0330.json'));ids={v['id']:v for v in atlas['verified']};assert atlas['allPassed']
html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));assert len(man)==79
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]};bs=[(k,fn,cfg['rig'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]];bs.extend((e['id'],e['file'],identity)for e in man)
ff=f[cf];e=np.unique(np.sort(ff[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def samples(v):return np.concatenate([v[idx],v[e].mean(1),v[ff].mean(1)])
Q0,Q1,Q2=[samples(v)for v in [x,y,z]]
for n,fn,rig in bs:
 b=(AT/fn).read_bytes();rr=ids[fn[:-4]];assert H(b)==rr['sha256'];bone=Bone(fn,rig);rest=np.maximum(-bone.signed(Q0,False,.5),0);before=np.maximum(-bone.signed(Q1,True,.5),0);after=np.maximum(-bone.signed(Q2,True,.5),0);ex0=before-rest;ex1=after-rest;d=after-before
 row={'bone':n,'samples':len(Q0),'baselineExtraOverPoint1':int((ex0>.1).sum()),'candidateExtraOverPoint1':int((ex1>.1).sum()),'newOverPoint1':int(((ex1>.1)&(ex0<=.1)).sum()),'worseningOverPoint1':int((d>.1).sum()),'maxExtraBefore':float(max(ex0.max(),0)),'maxExtraAfter':float(max(ex1.max(),0)),'maxWorse':float(max(d.max(),0))}
 out['bones'].append(row);save()
out['complete']=len(out['other'])==16 and len(out['bones'])==82;out['summary']={'newOther':sum(r['newRelativePose']for r in out['other']),'newOtherUncertain':sum(r['newUncertain']for r in out['other']),'newSelf':out['self']['newRelativePose'],'newShared':out['shared']['newBeyondSimplex'],'newBoneOverPoint1':sum(r['newOverPoint1']for r in out['bones']),'worseBoneOverPoint1':sum(r['worseningOverPoint1']for r in out['bones']),'maxBoneWorse':max(r['maxWorse']for r in out['bones'])};save();print(out['summary'],flush=True)
