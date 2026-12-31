"""Group every exact contacting child pair of selected shallow middle/
upper source-parent groups, not merely one witness per group. SAT axis
gap is not a volumetric depth. Exact later parent-set audit mandatory."""
from pathlib import Path
import json,gzip,numpy as np,hashlib,os,sys,collections
D=Path('../grid1400');G=Path('../grid0100');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1];P=D/(tag+'-part');q=json.load(open(P/'receipt.json'));ns=json.load(open(G/'actual-neighbors0100.json'));u=next(x for x in ns['neighbors']if x['muscle']=='v59TrapUpper');key=u['id'];a=G/(tag+'-actual-audit');ledger=json.load(gzip.open(a/(key+'-ledger.json.gz')));target={(x['parentA'],x['parentB'])for x in ledger['witnesses']}
def rd(p,t,h,dim=3):b=p.read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,dim)
X=rd(P/'middle-source-mm.bin','<f8',q['sourceMmSHA']);V=rd(P/'middle-decoded.bin','<f8',q['decodedSHA'])/S;F=rd(P/'middle-faces.bin','<u4',q['facesSHA']);pa=rd(P/'middle-parents.bin','<u4',q['parentSHA'],1).ravel()
def nbr(k,dim=3):
 q=u['files'][k];return rd(Path(q['path']),q['dtype'],q['hash'],dim)
A=nbr('positions')/S;AF=nbr('faces');pb=nbr('parents',1).ravel()
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();exec(s[s.index('def sat('):s.index("for k in ['v60DeltMid','v60DeltPost']")])
pairs=np.fromfile(a/(key+'-pairs.u32'),'<u4').reshape(-1,2);assert len(pairs)==ledger['broad']['exactCandidates'];groups={v:[]for v in target}
for i,j in pairs:
 k=(int(pa[i]),int(pb[j]))
 if k not in target:continue
 g,ax=sat(V[F[i]],A[AF[j]])
 if g<=1e-9:groups[k].append(dict(childA=int(i),childB=int(j),gapMm=float(g),axis=ax.tolist()))
assert all(groups.values());allGroups=[dict(key=key,parentA=p[0],parentB=p[1],maxAbsGap=max(max(-q['gapMm'],0)for q in w),childPairs=w,poseCenterMm=np.mean([V[F[q['childA']]].mean(0)for q in w],axis=0).tolist())for p,w in groups.items()]
cap=int(os.environ.get('QA_GROUP_CAP','80'));limit=float(os.environ.get('QA_GROUP_MAX_GAP','.03'));z=np.load(D/(tag+'.npz'));lo=z['lo'];hi=lo+z['step']*(z['n']-1); eligible=[v for v in allGroups if v['maxAbsGap']<=limit and all(((X[F[t['childA']]]>lo+1e-8)&(X[F[t['childA']]]<hi-1e-8)).all() for t in v['childPairs'])];picked=[];bucket=collections.Counter()
for v in sorted(eligible,key=lambda x:(x['maxAbsGap'],len(x['childPairs']))):
 b=tuple(np.floor(np.asarray(v['poseCenterMm'])/2).astype(int))
 if bucket[b]>=int(os.environ.get('QA_BUCKET_CAP','8')):continue
 bucket[b]+=1;picked.append(v)
 if len(picked)>=cap:break
acc={}
for q in picked:
 for v in q['childPairs']:
  for i in F[v['childA']]:acc[int(i)]=acc.get(int(i),np.zeros(3))-np.asarray(v['axis'])*(max(-v['gapMm'],0)+.003)
rows=[]
for i,v in acc.items():
 mag=np.linalg.norm(v)
 if mag>1e-12:rows.append(dict(source=X[i].tolist(),current=V[i].tolist(),safeDelta=(v/mag*min(.10,mag)).tolist(),weight=float(mag),safeAlpha=1.,sourceVertex=i))
out=dict(scope=__doc__,candidate=tag,rows=rows,targets=[dict(key=x['key'],parentA=x['parentA'],parentB=x['parentB'])for x in picked],selected=picked,groupSummary=dict(all=len(allGroups),eligible=len(eligible),selected=len(picked),gapQuantiles=np.quantile([x['maxAbsGap']for x in allGroups],[0,.1,.25,.5,.75,.9,1]).tolist()),releaseReady=False)
name=os.environ.get('QA_GUIDE_OUT','trap-group-guide0100.json');(G/name).write_text(json.dumps(out,indent=2));print(out['groupSummary'],'child',sum(len(x['childPairs'])for x in picked),'directions',len(rows))
