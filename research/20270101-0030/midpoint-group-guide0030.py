"""Generate same-rig exact-parent grouped separation targets for newly
encountered midpoint contacts. Child pair SAT axes are numerical planning
only. Never move a true owner or treat a target as an exact clearance."""
from pathlib import Path
import numpy as np,json,gzip,sys,os,hashlib
D=Path('../grid1400');G=Path('../grid0030');R=Path('/tmp/stock-midpoint0030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
tag=sys.argv[1];P=D/(tag+'-parts');q=json.load(open(G/(tag+'-pairdiff0030.json')));sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==134.75)
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();exec(s[s.index('def sat('):s.index("for k in ['v60DeltMid','v60DeltPost']")])
def rd(p,t,k,dim=3):b=p.read_bytes();assert H(b)==k;return np.frombuffer(b,t).reshape(-1,dim)
groups=[];data={}
for row in q['rows']:
 k,l=row['A'],row['B'];targets={tuple(x)for x in row['novelPairs'] if x}; 
 if not targets:continue
 r=next(x for x in json.load(open(P/'receipt.json'))['rows']if x['id']==k);X=rd(P/f'{k}-source-mm.bin','<f8',r['sourceMmSHA']);V=rd(P/f'{k}-decoded.bin','<f8',r['decodedSHA'])/S;F=rd(P/f'{k}-faces.bin','<u4',r['facesSHA']);pa=rd(P/f'{k}-parents.bin','<u4',r['parentSHA'],1).ravel()
 st=next(x for x in sr['source']if x['id']==l);A=rd(R/pose['files'][l]['name'],'<f4',pose['files'][l]['sha']).astype(float)/S;AF=rd(R/'reference'/st['files']['faces']['name'],'<u4',st['files']['faces']['sha'])
 p=np.fromfile(P/f'{k}--{l}-pairs.u32','<u4').reshape(-1,2);ledger=json.load(gzip.open(P/f'{k}--{l}-ledger.json.gz'));assert len(p)==ledger['broad']['exactCandidates']
 by={x:[]for x in targets}
 for i,j in p:
  key=(int(pa[i]),int(j))
  if key not in targets:continue
  gap,ax=sat(V[F[i]],A[AF[j]])
  if gap<=1e-9:by[key].append(dict(childA=int(i),childB=int(j),gapMm=float(gap),axis=ax.tolist()))
 assert all(by.values()),[(k,l,x)for x in targets if not by[x]]
 for key,w in by.items():groups.append(dict(A=k,B=l,parentA=key[0],parentB=key[1],maxAbsGap=max(max(-x['gapMm'],0)for x in w),children=w))
 data[k]=(X,V,F)
cap=int(os.environ.get('QA_GROUP_CAP','12'));limit=float(os.environ.get('QA_GROUP_MAX_GAP','.08'));eligible=[q for q in groups if q['maxAbsGap']<=limit];picked=sorted(eligible,key=lambda x:(x['maxAbsGap'],len(x['children'])))[:cap]
assert picked;acc={}
for q in picked:
 k=q['A'];X,V,F=data[k]
 for w in q['children']:
  for i in F[w['childA']]:
   key=(k,int(i));acc[key]=acc.get(key,np.zeros(3))-np.asarray(w['axis'])*(max(-w['gapMm'],0)+.003)
rows=[]
for(k,i),v in acc.items():
 X,V,F=data[k];mag=np.linalg.norm(v)
 if mag>1e-12:rows.append(dict(muscle=k,source=X[i].tolist(),current=V[i].tolist(),safeDelta=(v/mag*min(.08,mag)).tolist(),safeAlpha=1.,visibilityWeight=float(mag),sourceVertex=i))
out=dict(scope=__doc__,kind='crease',candidate=tag,rows=rows,targets=[dict(A=x['A'],B=x['B'],parentA=x['parentA'],parentB=x['parentB'])for x in picked],selected=picked,allGroups=groups,releaseReady=False)
name=os.environ.get('QA_GROUP_OUT','midpoint-group-guide0030.json');(G/name).write_text(json.dumps(out,indent=2));print('novel groups',len(groups),'eligible',len(eligible),'selected',len(picked),'children',sum(len(x['children'])for x in picked),'directions',len(rows),'sorted gaps',[(x['A'],x['B'],round(x['maxAbsGap'],6),len(x['children']))for x in sorted(groups,key=lambda x:x['maxAbsGap'])])
